# 🧬 SimDock Polymer v2.0
> **Universal Polymer-Enzyme Catalytic Simulation Engine**

SimDock Polymer is a decoupled, high-fidelity simulation engine designed to evaluate the catalytic viability of target enzymes against synthetic and natural polymer chains. The pipeline combines structure-aware docking, coordinate-driven fragment growth, class-specific geometric filters, and molecular dynamics (MD) verification to determine if a polymer chain is properly oriented in the active site for biocatalytic degradation.

---

## 🔬 Supported Enzyme Database

The engine supports the following biocatalysts natively configured in `data/enzymes.json`:

| Enzyme | PDB ID | Class / Mechanism | Targeted Scissile Bond | Cutoff Distance |
| :--- | :--- | :--- | :--- | :--- |
| **PETase** | `5XJH` | Serine Hydrolase | Ester (Terminal Carbonyl) | 4.5 Å |
| **Cutinase** | `3GBS` | Serine Hydrolase | Ester (Terminal Carbonyl) | 4.5 Å |
| **LCC Cutinase** | `4EB0` | Serine Hydrolase | Ester (Terminal Carbonyl) | 4.5 Å |
| **Nylonase** | `2D24` | Serine Hydrolase | Amide (Any Carbonyl) | 4.5 Å |
| **Amylase** | `1HNY` | Glycoside Hydrolase | Glycosidic Bond (Any Carbon) | 3.5 Å |
| **Cellulase Cel48F** | `1FAE` | Glycoside Hydrolase | Glycosidic Bond (Any Carbon) | 3.5 Å |

---

## ⚡ Key Technical Features

* **Glassmorphic React/Vite UI**: A sleek, dark-themed user interface displaying real-time simulation progress, live terminal logging, interactive 3D structures (via `3Dmol.js`), and MD stability traffic lights.
* **Decoupled FastAPI Backend**: Runs long simulations asynchronously in background threads, eliminating HTTP timeout and connection drop issues.
* **PropKa Protonation Correction**: Automatically determines residues' protonation states at pH 7.0 using `propka3` before running Molecular Dynamics.
* **Interior & Terminal Docking**: Evaluates both terminal positions and interior chain segments to model processive polymer cleavage.
* **Processivity Scoring**: Slides a docking window downstream of the cleavage site to calculate productive rebinding sites per polymer chain.
* **GAFF2 Parameterization Validation**: Assures forcefield parameters are successfully assigned to small-molecule polymer fragments in OpenMM.

---

## 🚀 Execution & Setup Guide

### 1. Running Locally (WSL2 / Linux / macOS)
You can run the decoupled FastAPI and React interface locally on your machine:

#### Prerequisites
* **WSL2** (for Windows users) or a Linux/macOS environment.
* Conda/Miniconda or **micromamba**.

#### Setup Environment
```bash
# Clone the repository
git clone https://github.com/messiay/PolymerDock.git polymerDock
cd polymerDock

# Create the conda environment with heavy scientific solvers
conda create -n simdock -c conda-forge openmm mdtraj rdkit biopython openmmforcefields openff-toolkit ambertools -y
conda activate simdock

# Install additional packages
pip install meeko gemmi pdbfixer fastapi uvicorn pydantic matplotlib pyyaml pandas scipy numpy propka
```

#### Compile and Start
```bash
# 1. Build the React frontend
cd frontend
npm install
npm run build
cd ..

# 2. Start the FastAPI uvicorn server
uvicorn api:app --host 0.0.0.0 --port 8501
```
Open your browser and navigate to **`http://localhost:8501`**.

---

### 🐳 2. Running via Docker
A fully self-contained Dockerfile is provided to isolate all setup steps, conda environments, and system binaries (`gnina` and `vina` docking solvers):

```bash
# Build the Docker image
docker build -t polymerdock .

# Run the container mapping port 8501
docker run -p 8501:8501 --gpus all polymerdock
```

---

### ☁️ 3. Running in Google Colab (Cloud GPU)
For cloud-based execution using Colab's free GPU resources:
1. Open the [SimDock_Colab.ipynb](SimDock_Colab.ipynb) notebook.
2. Ensure your Colab runtime is set to **GPU** (**Runtime > Change runtime type > T4 GPU**).
3. Execute the cells sequentially. The notebook will automatically configure the Conda solvers, set up the directory, and spin up a Cloudflare Tunnel.
4. Click the public `https://*.trycloudflare.com` URL printed at the end of the script to open your dashboard.

---

## 📚 Citation

If you use SimDock Polymer in your research or publications, please cite:

```bibtex
@article{messiay2026simdock,
  title={SimDock Polymer v2.0: A Decoupled, Multi-Tier Simulation Engine for biocatalytic degradation of synthetic and natural polymers},
  author={Arjun, et al.},
  journal={Journal of Chemical Information and Modeling},
  volume={--},
  pages={--},
  year={2026},
  publisher={ACS},
  doi={10.1021/acs.jcim.xxxxxxx}
}
```

---

## 📄 License
This project is licensed under the MIT License - see the LICENSE file for details.
