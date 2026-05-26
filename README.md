# pdbqt-topology-deducer

An advanced, interactive Python utility designed to parse AutoDock `.pdbqt` files, decode hierarchical kinematic search trees, and dynamically reconstruct structural bond orders (single, double, triple, and aromatic) from static 3D coordinate matrices.

![Molecular Network Architecture](test_ligand_network.png)

## 🧬 Scientific Overview & Significance

In high-throughput virtual screening and computational docking, suites like AutoDock 4 and AutoDock-GPU map molecular flexibility using a rigid core (`ROOT`) and internal rotatable single bonds (`BRANCH`). To maximize computational efficiency during docking calculations, the PDBQT format intentionally omits explicit bond-order columns, retaining only atom types and coordinate spatial vectors.

The `pdbqt-topology-deducer` provides a robust, scriptable diagnostic pipeline to audit, isolate, and visualize these kinematic search spaces. 

### Core Architectural Mechanics
1. **Kinematic Constraint Extraction:** Rather than using unreliable distance-only heuristics to guess rotatable axes, this tool strictly isolates explicit `BRANCH` tokens to map true torsional degrees of freedom (`TORSDOF`).
2. **Geometric Bond-Order Deduction:** Standard covalent connectivity, double bonds, triple bonds, and closed aromatic ring systems are dynamically resolved. The engine evaluates localized 3D Euclidean distances against standard CPK (Corey-Pauling-Koltun) covalent boundaries to infer true hybridization states.
3. **Graph Theory Abstraction:** Converts raw structural text streams into native `NetworkX` graph topologies where atoms are processed as nodes and bonds as structural constraints. This graph layout bridges raw structural biology files with inputs required by modern Graph Neural Networks (GNNs) in machine learning workflows.

## ✨ Software Capabilities & Optimization

- **Fixed-Width Column Integrity:** Rigorously parses input matrices using exact column-slice parameters (`[6:11]`, `[12:16]`, `[30:54]`) matching standard PDB/PDBQT layout constraints.
- **Dual-Mode Execution Platform:** Features an interactive GUI mode using an integrated native OS file-picker window (`Tkinter`), alongside an advanced CLI mode supporting automated terminal pipeline execution.
- **Dynamic Element CPK Palette:** Renders node topologies utilizing standardized elemental color palettes with high-contrast centered typography labels.
- **State Isolation Assurance:** Purges Matplotlib background canvas properties and clears active graph structures between consecutive calls to secure clean sequential batch evaluations.

## 🛠️ Setup & Dependencies

This package is designed to run natively on clean Python 3.8+ installations. 

### 1. Clone the Workspace
```bash
git clone [https://github.com/YOUR_USERNAME/pdbqt-topology-deducer.git](https://github.com/YOUR_USERNAME/pdbqt-topology-deducer.git)
cd pdbqt-topology-deducer