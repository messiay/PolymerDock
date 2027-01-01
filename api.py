import os
import uuid
import threading
import shutil
import urllib.request
import json
import yaml
import logging
from fastapi import FastAPI, BackgroundTasks, HTTPException
from fastapi.middleware.cors import CORSMiddleware
from fastapi.staticfiles import StaticFiles
from fastapi.responses import FileResponse
from pydantic import BaseModel

# Import SimDock modules
from src.builder import build_polymer, get_active_site_center, validate_input_structure
from src.docking import dock_anchor
from src.grower import grow_polymer
from src.optimizer import local_grid_optimize
from src.scanner import scan_catalytic_viability
from src.scorer import score_binding
from src.validator import run_md_simulation, analyze_trajectory, OPENMM_AVAILABLE, OPENMM_ERROR
from src.utils import save_complex

app = FastAPI(title="SimDock Polymer v2.0 API")

# Configure CORS
app.add_middleware(
    CORSMiddleware,
    allow_origins=["*"],
    allow_credentials=True,
    allow_methods=["*"],
    allow_headers=["*"],
)

# In-memory task store
SIMULATION_TASKS = {}
SIMULATION_TASKS_LOCK = threading.Lock()

# Custom logger for simdock
logger = logging.getLogger('simdock')
logger.setLevel(logging.INFO)

# Load configuration and enzymes database helper functions
def load_config():
    with open("config.yaml", "r") as f:
        return yaml.safe_load(f)

def load_enzymes():
    with open("data/enzymes.json", "r") as f:
        return json.load(f)

class SimulationRequest(BaseModel):
    enzyme: str
    smiles: str
    length: int
    quick_test: bool = True

class TaskLogHandler(logging.Handler):
    def __init__(self, task_id):
        super().__init__()
        self.task_id = task_id
        self.setFormatter(logging.Formatter('%(asctime)s [%(levelname)s] %(message)s'))

    def emit(self, record):
        log_entry = self.format(record)
        with SIMULATION_TASKS_LOCK:
            if self.task_id in SIMULATION_TASKS:
                SIMULATION_TASKS[self.task_id]['logs'].append(log_entry)

def generate_mock_anchor_poses(anchor_mol, center, num_poses=9):
    from rdkit import Chem
    import numpy as np
    poses = []
    conf = anchor_mol.GetConformer()
    coords = np.array([conf.GetAtomPosition(i) for i in range(anchor_mol.GetNumAtoms())])
    centroid = np.mean(coords, axis=0)
    translation = center - centroid
    
    # Base translated molecule
    base_mol = Chem.Mol(anchor_mol)
    b_conf = base_mol.GetConformer()
    for i in range(base_mol.GetNumAtoms()):
        pos = np.array(b_conf.GetAtomPosition(i))
        b_conf.SetAtomPosition(i, pos + translation)
        
    poses.append(base_mol)
    
    # Slightly perturbed versions for remaining modes
    r = np.random.RandomState(42)
    for p in range(1, num_poses):
        perturbed_mol = Chem.Mol(base_mol)
        p_conf = perturbed_mol.GetConformer()
        offset = r.normal(0.0, 0.8, size=3)
        for i in range(perturbed_mol.GetNumAtoms()):
            pos = np.array(p_conf.GetAtomPosition(i))
            p_conf.SetAtomPosition(i, pos + offset)
        poses.append(perturbed_mol)
    return poses

def run_pipeline_thread(task_id, request: SimulationRequest):
    # Setup directories
    task_dir = os.path.join("results", task_id)
    os.makedirs(task_dir, exist_ok=True)
    
    # Add custom logging handler for this task
    task_log_handler = TaskLogHandler(task_id)
    logger.addHandler(task_log_handler)
    
    # Add a file logging handler for backup
    file_handler = logging.FileHandler(os.path.join(task_dir, 'run.log'))
    file_handler.setFormatter(logging.Formatter('%(asctime)s [%(levelname)s] %(message)s'))
    logger.addHandler(file_handler)
    
    try:
        config = load_config()
        enzymes_db = load_enzymes()
        enzyme_data = enzymes_db[request.enzyme]
        
        # Override output_dir in config path so that file outputs save inside the task_dir
        config['paths']['output_dir'] = task_dir
        
        with SIMULATION_TASKS_LOCK:
            SIMULATION_TASKS[task_id]['progress'] = 0.05
            SIMULATION_TASKS[task_id]['phase'] = "Phase 1: Input structure generation & validation"
            
        logger.info(f"═══ Phase 1: Input structure generation & validation ═══")
        scissile_type = enzyme_data.get('scissile_bond_type', 'ester_carbonyl')
        if 'ester' in scissile_type:
            linkage_type = 'ester'
        elif 'amide' in scissile_type:
            linkage_type = 'amide'
        elif 'glycosidic' in scissile_type:
            linkage_type = 'glycosidic'
        else:
            linkage_type = 'ester'
            
        logger.info(f"Generating 3D polymer coordinates ({linkage_type} linkage)...")
        polymer = build_polymer(request.smiles, request.length, config, linkage_type=linkage_type)
        success, checks = validate_input_structure(polymer)
        logger.info(f"Polymer validation checks: {checks}")
        if not success:
            raise RuntimeError(f"Input polymer structure failed validation checks: {checks}")
            
        pdb_file = f"data/{enzyme_data['pdb_id'].lower()}.pdb"
        if not os.path.exists(pdb_file):
            logger.info(f"Enzyme PDB {pdb_file} not found locally. Downloading...")
            os.makedirs("data", exist_ok=True)
            urllib.request.urlretrieve(f"https://files.rcsb.org/download/{enzyme_data['pdb_id']}.pdb", pdb_file)
            logger.info(f"Downloaded {pdb_file}")
            
        # Run PropKa protonation correction (Feature F1)
        from src.propka_utils import correct_protonation_states
        pdb_file = correct_protonation_states(pdb_file, ph=7.0, output_dir=task_dir)
            
        center = get_active_site_center(pdb_file, enzyme_data['catalytic_residues'])
        logger.info(f"Active site center: [{center[0]:.2f}, {center[1]:.2f}, {center[2]:.2f}]")
        
        with SIMULATION_TASKS_LOCK:
            SIMULATION_TASKS[task_id]['progress'] = 0.20
            SIMULATION_TASKS[task_id]['phase'] = "Phase 2: Anchor docking & growth loop (Funnel)"
            
        logger.info(f"═══ Phase 2: Anchor docking & growth loop (Funnel) ═══")
        anchor_length = config['docking'].get('anchor_length', 3)
        logger.info(f"Building {anchor_length}-mer anchor fragment ({linkage_type} linkage)...")
        anchor_base = build_polymer(request.smiles, anchor_length, config, linkage_type=linkage_type)
        
        engine_path = config['paths'].get('gnina_binary', 'gnina')
        has_docking_engine = (shutil.which(engine_path) is not None or 
                              shutil.which(config['paths'].get('vina_binary', 'vina')) is not None)
        
        num_modes = config['docking'].get('num_modes', 9)
        if has_docking_engine:
            logger.info("Real docking engine detected. Running interior anchor docking...")
            from src.docking import dock_all_interior_positions
            anchor_data = dock_all_interior_positions(polymer, pdb_file, center, config, chain_length=request.length)
        else:
            logger.info(f"No docking engine found on PATH. Generating {num_modes} mock anchor poses around active site center...")
            anchor_poses = generate_mock_anchor_poses(anchor_base, center, num_poses=num_modes)
            anchor_data = [{'mol': p, 'chain_start': 0, 'is_interior': False} for p in anchor_poses]
            
        if not anchor_data:
            raise RuntimeError("Docking returned 0 poses.")
            
        logger.info(f"Docking returned {len(anchor_data)} anchor poses.")
        
        remaining_growth = request.length - anchor_length
        logger.info(f"Growing each of {len(anchor_data)} anchor poses by {remaining_growth} monomers to {request.length}-mer...")
        grown_poses = []
        for i, pose_entry in enumerate(anchor_data):
            anchor_pose = pose_entry['mol']
            start_pos = pose_entry['chain_start']
            logger.info(f"  Pose {i+1}/{len(anchor_data)} (Start monomer: {start_pos}): Growing...")
            if remaining_growth > 0:
                grown = grow_polymer(anchor_pose, request.smiles, request.length, pdb_file, config, linkage_type=linkage_type)
            else:
                grown = anchor_pose
                
            if grown is not None:
                logger.info(f"  Pose {i+1}/{len(anchor_data)}: ✓ Growth succeeded ({grown.GetNumAtoms()} atoms)")
                logger.info(f"    Optimizing pose geometry via local grid search...")
                optimized_grown = local_grid_optimize(grown, pdb_file, enzyme_data, config)
                grown_poses.append({
                    'pose_num': i+1,
                    'mol': optimized_grown,
                    'chain_start': start_pos,
                    'is_interior': start_pos > 0
                })
            else:
                logger.info(f"  Pose {i+1}/{len(anchor_data)}: ✗ Growth FAILED (unresolvable clashes)")
                
        if not grown_poses:
            raise RuntimeError("All anchor poses failed to grow clash-free.")
            
        logger.info(f"Growth complete: {len(grown_poses)}/{len(anchor_data)} poses survived.")
        
        with SIMULATION_TASKS_LOCK:
            SIMULATION_TASKS[task_id]['progress'] = 0.50
            SIMULATION_TASKS[task_id]['phase'] = "Phase 3: Catalytic Geometry Filter & MM-GBSA Scoring"
            
        logger.info(f"═══ Phase 3: Catalytic Geometry Filter & MM-GBSA Scoring ═══")
        passing_poses = []
        for p_entry in grown_poses:
            pose_num = p_entry['pose_num']
            grown_mol = p_entry['mol']
            start_pos = p_entry['chain_start']
            is_interior = p_entry['is_interior']
            
            ligand_pdb = os.path.join(task_dir, f"grown_pose_{pose_num}.pdb")
            complex_pdb = os.path.join(task_dir, f"complex_pose_{pose_num}.pdb")
            from rdkit import Chem
            Chem.MolToPDBFile(grown_mol, ligand_pdb)
            save_complex(pdb_file, grown_mol, complex_pdb)
            
            geom = scan_catalytic_viability(complex_pdb, enzyme_data, config, return_details=True)
            verdict = geom['verdict']
            distance = geom['distance']
            cutoff = geom['cutoff']
            attack_angle = geom['attack_angle']
                
            if verdict == 'PASS':
                angle_str = f", angle {attack_angle:.1f}°" if attack_angle is not None else ""
                logger.info(f"  Pose {pose_num} (Start: {start_pos}): ✓ PASS (distance {distance:.1f}Å < {cutoff:.1f}Å{angle_str})")
                score_data = score_binding(complex_pdb, ligand_resname='UNL', config=config)
                logger.info(f"  Pose {pose_num}: Score = {score_data['final_score']:.2f} kcal/mol (SASA: {score_data['buried_sasa']:.1f} Å²)")
                passing_poses.append({
                    'pose_num': pose_num,
                    'grown_mol': grown_mol,
                    'ligand_pdb': ligand_pdb,
                    'complex_pdb': complex_pdb,
                    'distance': distance,
                    'cutoff': cutoff,
                    'attack_angle': attack_angle,
                    'angle_pass': geom['angle_pass'],
                    'score_data': score_data,
                    'chain_start': start_pos,
                    'is_interior': is_interior
                })
            else:
                logger.info(f"  Pose {pose_num} (Start: {start_pos}): ✗ REJECTED (distance {distance:.1f}Å > {cutoff:.1f}Å)")
                
        n_passed = len(passing_poses)
        logger.info(f"Filter complete: {n_passed}/{len(grown_poses)} poses passed catalytic geometry check.")
        if n_passed == 0:
            logger.info("🚨 No poses passed the strict geometry filter. Activating Dynamic Fallback (Induced-Fit MD Mode)...")
            all_evaluated_poses = []
            for p_entry in grown_poses:
                pose_num = p_entry['pose_num']
                grown_mol = p_entry['mol']
                start_pos = p_entry['chain_start']
                is_interior = p_entry['is_interior']
                
                ligand_pdb = os.path.join(task_dir, f"grown_pose_{pose_num}.pdb")
                complex_pdb = os.path.join(task_dir, f"complex_pose_{pose_num}.pdb")
                
                geom_fb = scan_catalytic_viability(complex_pdb, enzyme_data, config, return_details=True)
                dist = geom_fb['distance']
                score_data = score_binding(complex_pdb, ligand_resname='UNL', config=config)
                
                all_evaluated_poses.append({
                    'pose_num': pose_num,
                    'grown_mol': grown_mol,
                    'ligand_pdb': ligand_pdb,
                    'complex_pdb': complex_pdb,
                    'distance': dist,
                    'cutoff': geom_fb['cutoff'],
                    'attack_angle': geom_fb['attack_angle'],
                    'angle_pass': geom_fb['angle_pass'],
                    'score_data': score_data,
                    'chain_start': start_pos,
                    'is_interior': is_interior
                })
            
            # Sort by composite score: energy + 100 * distance
            all_evaluated_poses.sort(key=lambda p: p['score_data']['final_score'] + 100.0 * p['distance'])
            best_fallback = all_evaluated_poses[0]
            logger.info(f"Selected Pose #{best_fallback['pose_num']} as fallback (distance: {best_fallback['distance']:.2f}Å, score: {best_fallback['score_data']['final_score']:.2f} kcal/mol)")
            passing_poses.append(best_fallback)
            n_passed = 1
            
        # Rank by score (lower score is better)
        passing_poses.sort(key=lambda p: p['score_data']['final_score'])
        logger.info(f"Ranked {n_passed} poses by binding energy.")
        for rank, p in enumerate(passing_poses):
            logger.info(f"  Rank {rank+1}: Pose {p['pose_num']} — {p['score_data']['final_score']:.2f} kcal/mol")
            
        with SIMULATION_TASKS_LOCK:
            SIMULATION_TASKS[task_id]['progress'] = 0.70
            SIMULATION_TASKS[task_id]['phase'] = "Phase 4: Molecular Dynamics Validation (OpenMM)"
            
        logger.info(f"═══ Phase 4: Molecular Dynamics Validation (OpenMM) ═══")
        n_to_validate = min(config.get('md', {}).get('validate_top_n', 3), n_passed)
        md_results = []
        is_mock_run = False
        
        for rank in range(n_to_validate):
            p = passing_poses[rank]
            logger.info(f"  Running MD on Rank {rank+1} (Pose {p['pose_num']})...")
            
            traj_dcd, is_mock, solvated_pdb = run_md_simulation(p['complex_pdb'], p['ligand_pdb'], config, quick_test=request.quick_test)
            if is_mock:
                is_mock_run = True
                logger.warning("OpenMM unavailable. MD results are MOCK DATA.")
                
            md_analysis = analyze_trajectory(traj_dcd, p['complex_pdb'], config, ligand_resname='UNL', enzyme_data=enzyme_data, solvated_pdb=solvated_pdb)
            logger.info(f"  Rank {rank+1}: {md_analysis['verdict']} (RMSD: {md_analysis['avg_rmsd']:.2f}Å, Cat.Dist: {md_analysis['avg_distance']:.2f}Å)")
            
            if os.path.exists(traj_dcd):
                try:
                    traj_score = score_binding(p['complex_pdb'], trajectory_dcd=traj_dcd, ligand_resname='UNL', config=config, solvated_pdb=solvated_pdb)
                    logger.info(f"  Rank {rank+1}: Trajectory-averaged score = {traj_score['final_score']:.2f} kcal/mol")
                    p['score_data'] = traj_score
                except Exception as e:
                    logger.warning(f"  Trajectory-averaged scoring failed: {e}")
                    
            md_results.append({
                **p,
                'md_analysis': md_analysis,
                'traj_dcd': traj_dcd
            })
            
            with SIMULATION_TASKS_LOCK:
                SIMULATION_TASKS[task_id]['progress'] = 0.70 + (0.20 * (rank + 1) / n_to_validate)
                
        # Find the best pose
        stable_results = [r for r in md_results if r['md_analysis']['verdict'] == 'STABLE']
        if stable_results:
            best = min(stable_results, key=lambda r: r['score_data']['final_score'])
        else:
            best = min(md_results, key=lambda r: r['score_data']['final_score'])
            
        # Save canonical outputs for this task
        best_complex = os.path.join(task_dir, "complex.pdb")
        best_ligand = os.path.join(task_dir, "grown_poly.pdb")
        if os.path.abspath(best['complex_pdb']) != os.path.abspath(best_complex):
            shutil.copy(best['complex_pdb'], best_complex)
        if os.path.abspath(best['ligand_pdb']) != os.path.abspath(best_ligand):
            shutil.copy(best['ligand_pdb'], best_ligand)
        if os.path.exists(best['traj_dcd']):
            dest_traj = os.path.join(task_dir, "trajectory.dcd")
            if os.path.abspath(best['traj_dcd']) != os.path.abspath(dest_traj):
                shutil.copy(best['traj_dcd'], dest_traj)
            
        effective_cutoff = float(best.get('cutoff', config['filters']['catalytic_cutoff']))
        logger.info("═══ Pipeline Complete ═══")
        logger.info(f"Best pose: #{best['pose_num']} | Score: {best['score_data']['final_score']:.2f} | "
                    f"Geometry: {'PASS' if best['distance'] < effective_cutoff else 'FAIL'} | "
                    f"MD: {best['md_analysis']['verdict']}")
        
        # Calculate processivity score (Feature F3)
        try:
            from src.processivity import estimate_processivity
            processity_results = estimate_processivity(
                polymer, pdb_file, cleavage_position=best['chain_start'],
                enzyme_data=enzyme_data, config=config, chain_length=request.length
            )
            processivity_score = processity_results['processivity_score']
            logger.info(f"Processivity Score calculated: {processivity_score}")
        except Exception as e:
            logger.warning(f"Failed to calculate processivity score: {e}")
            processivity_score = 0
            processity_results = {"productive_sites": [], "positions_checked": 0}
            
        # Prepare task result dictionary
        final_results = {
            "best_pose_num": best['pose_num'],
            "score": float(best['score_data']['final_score']),
            "interaction_energy": float(best['score_data']['interaction_energy']),
            "solvation_energy": float(best['score_data']['nonpolar_solvation']),
            "sasa": float(best['score_data']['buried_sasa']),
            "attack_distance": float(best['distance']),
            "catalytic_cutoff": effective_cutoff,
            "attack_angle": best.get('attack_angle'),
            "angle_pass": bool(best.get('angle_pass', False)),
            "md_verdict": best['md_analysis']['verdict'],
            "avg_rmsd": float(best['md_analysis']['avg_rmsd']),
            "avg_distance": float(best['md_analysis']['avg_distance']),
            "is_mock": is_mock_run,
            "openmm_available": OPENMM_AVAILABLE,
            "openmm_error": OPENMM_ERROR,
            "all_poses_count": len(grown_poses),
            "passing_poses_count": n_passed,
            "validated_poses_count": len(md_results),
            "best_pose_chain_start": int(best['chain_start']),
            "best_pose_is_interior": bool(best['is_interior']),
            "processivity_score": int(processivity_score),
            "processivity_checked_positions": int(processity_results['positions_checked']),
            "linkage_type": linkage_type
        }
        
        with SIMULATION_TASKS_LOCK:
            SIMULATION_TASKS[task_id]['progress'] = 1.0
            SIMULATION_TASKS[task_id]['status'] = "completed"
            SIMULATION_TASKS[task_id]['phase'] = "Completed successfully"
            SIMULATION_TASKS[task_id]['results'] = final_results
            
    except Exception as e:
        logger.exception(f"Simulation pipeline failed with error: {e}")
        with SIMULATION_TASKS_LOCK:
            SIMULATION_TASKS[task_id]['status'] = "failed"
            SIMULATION_TASKS[task_id]['phase'] = "Failed"
            SIMULATION_TASKS[task_id]['error'] = str(e)
            
    finally:
        # Clean up logger handlers to prevent leak
        logger.removeHandler(task_log_handler)
        logger.removeHandler(file_handler)
        file_handler.close()

@app.get("/api/enzymes")
def get_enzymes():
    try:
        return load_enzymes()
    except Exception as e:
        raise HTTPException(status_code=500, detail=f"Failed to load enzymes: {e}")

@app.post("/api/simulate")
def start_simulation(request: SimulationRequest, background_tasks: BackgroundTasks):
    # Validate enzyme
    try:
        enzymes_db = load_enzymes()
        if request.enzyme not in enzymes_db:
            raise HTTPException(status_code=400, detail=f"Enzyme '{request.enzyme}' not found in database.")
    except HTTPException:
        raise
    except Exception as e:
        raise HTTPException(status_code=500, detail=f"Enzymes database error: {e}")
        
    task_id = str(uuid.uuid4())
    
    with SIMULATION_TASKS_LOCK:
        SIMULATION_TASKS[task_id] = {
            "status": "running",
            "progress": 0.0,
            "phase": "Initialized",
            "logs": [],
            "results": None,
            "error": None
        }
        
    background_tasks.add_task(run_pipeline_thread, task_id, request)
    return {"task_id": task_id}

@app.get("/api/status/{task_id}")
def get_task_status(task_id: str):
    with SIMULATION_TASKS_LOCK:
        if task_id not in SIMULATION_TASKS:
            raise HTTPException(status_code=404, detail="Task not found")
        return SIMULATION_TASKS[task_id]

@app.get("/api/files/{task_id}/{file_type}")
def get_task_file(task_id: str, file_type: str):
    task_dir = os.path.join("results", task_id)
    if not os.path.exists(task_dir):
        raise HTTPException(status_code=404, detail="Task directory not found")
        
    if file_type == "complex":
        file_path = os.path.join(task_dir, "complex.pdb")
    elif file_type == "ligand":
        file_path = os.path.join(task_dir, "grown_poly.pdb")
    elif file_type == "trajectory":
        file_path = os.path.join(task_dir, "trajectory.dcd")
    else:
        raise HTTPException(status_code=400, detail="Invalid file type. Available: complex, ligand, trajectory")
        
    if not os.path.exists(file_path):
        raise HTTPException(status_code=404, detail=f"File {file_type} not generated or not found.")
        
    return FileResponse(file_path, filename=os.path.basename(file_path))

# Mount Frontend static files (built Vite React bundle) if the directory exists
frontend_dist = os.path.join("frontend", "dist")
if os.path.exists(frontend_dist):
    app.mount("/", StaticFiles(directory=frontend_dist, html=True), name="frontend")
else:
    @app.get("/")
    def index_fallback():
        return {"message": "SimDock Polymer API running. Please compile the React frontend inside frontend/dist to serve the UI."}
