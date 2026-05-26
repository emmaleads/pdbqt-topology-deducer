#!/usr/bin/env python3
"""
Advanced PDBQT Network Parser + Topology Deducer v3.0
-----------------------------------------------------
Features:
  ✓ Fixed-width column parsing matching standard PDBQT specification
  ✓ TORSDOF parsed as authoritative kinematic torsion constraint count
  ✓ Dual-Mode: Interactive GUI file browser with clean CLI fallback
  ✓ Advanced Bond-Order Deduction Engine (Single, Double, Triple, Aromatic)
  ✓ High-resolution visualization with dynamic element-based CPK coloring
  ✓ Explicit canvas memory cleanup avoiding multi-run state contamination
"""

import os
import sys
import math
import argparse
import tkinter as tk
from tkinter import filedialog

import networkx as nx
import matplotlib
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

# ─────────────────────────────────────────────────────────────
# Constants & Structural Mapping Context
# ─────────────────────────────────────────────────────────────

COVALENT_RADII: dict[str, float] = {
    "H":  0.31, "HD": 0.31,
    "C":  0.76, "A":  0.76,
    "N":  0.71, "NA": 0.71,
    "O":  0.66, "OA": 0.66,
    "S":  1.05, "SA": 1.05,
    "P":  1.07,
    "F":  0.57,
    "Cl": 1.02,
    "Br": 1.20,
    "I":  1.39,
}

ELEMENT_COLORS: dict[str, str] = {
    "C":  "#2d2d2d",  # Charcoal Dark Grey
    "A":  "#4a4a4a",  # Distinct Aromatic Carbon Slate
    "N":  "#4477FF",  # Classic Nitrogen Blue
    "NA": "#2255CC",  # Acceptor Nitrogen
    "O":  "#EE2222",  # Vivid Oxygen Red
    "OA": "#AA1111",  # Acceptor Oxygen
    "S":  "#DDBB00",  # Sulfur Yellow
    "SA": "#BB9900",
    "H":  "#EEEEEE",  # Light Hydrogen Grey
    "HD": "#CCCCCC",
    "P":  "#FF8800",  # Phosphorus Orange
    "F":  "#33CC33",  # Halogen Green
    "Cl": "#66DD44",
    "Br": "#882200",
    "I":  "#880088",
}

# PDBQT fixed-width column slices (0-based indexing)
_COL_SERIAL   = slice(6,  11)   # Atom serial number
_COL_NAME     = slice(12, 16)   # Atom name
_COL_X        = slice(30, 38)   # Coordinate X
_COL_Y        = slice(38, 46)   # Coordinate Y
_COL_Z        = slice(46, 54)   # Coordinate Z


# ─────────────────────────────────────────────────────────────
# Core Parser Engine Class
# ─────────────────────────────────────────────────────────────

class PDBQTParser:
    """Parses a PDBQT file, infers geometric bond orders, and maps kinematic properties."""

    def __init__(self, filepath: str, include_hydrogens: bool = True):
        if not os.path.isfile(filepath):
            raise FileNotFoundError(f"File not found: {filepath}")
        self.filepath = filepath
        self.include_hydrogens = include_hydrogens
        self._reset()

    def _reset(self) -> None:
        """Purges instance properties between iterative runs."""
        self.atoms: dict[int, dict] = {}
        self.graph: nx.Graph = nx.Graph()
        self.torsdof: int = 0
        self._rotatable_edges: set[tuple[int, int]] = set()

    def parse(self) -> None:
        """Executes full token extraction and initiates topology inference rules."""
        self._reset()

        with open(self.filepath, "r") as fh:
            for raw_line in fh:
                line = raw_line.rstrip("\n")
                if not line:
                    continue
                self._dispatch(line)

        self._infer_bonds_and_orders()

    def _dispatch(self, line: str) -> None:
        """Routes parsed metadata lines to targeted functional handlers."""
        if line.startswith(("ATOM", "HETATM")):
            self._parse_atom(line)
        elif line.startswith("BRANCH"):
            self._parse_branch(line)
        elif line.startswith("TORSDOF"):
            self._parse_torsdof(line)

    def _parse_atom(self, line: str) -> None:
        """Extracts spatial values using strict fixed-width token column definitions."""
        try:
            serial   = int(line[_COL_SERIAL])
            name     = line[_COL_NAME].strip()
            x        = float(line[_COL_X])
            y        = float(line[_COL_Y])
            z        = float(line[_COL_Z])
            ad_type  = line.split()[-1].strip()

            # Optional hydrogen filtering block
            if not self.include_hydrogens and ad_type in ("H", "HD"):
                return

            self.atoms[serial] = {
                "name":   name,
                "type":   ad_type,
                "coords": (x, y, z),
            }
            self.graph.add_node(serial, element=ad_type)

        except (ValueError, IndexError) as exc:
            print(f"[WARN] Line skipped during structural parse: {exc}\n  Line: {line!r}")

    def _parse_branch(self, line: str) -> None:
        """Logs explicit kinematic tree branch parameters directly as active torsions."""
        parts = line.split()
        try:
            a, b = int(parts[1]), int(parts[2])
            key  = tuple(sorted((a, b)))
            self._rotatable_edges.add(key)
            self.graph.add_edge(a, b, type="rotatable")
        except (ValueError, IndexError):
            pass

    def _parse_torsdof(self, line: str) -> None:
        """Captures the computational torsional degrees of freedom limit metric."""
        try:
            self.torsdof = int(line.split()[1])
        except (ValueError, IndexError):
            pass

    def _infer_bonds_and_orders(self) -> None:
        """
        Deduces structural connection boundaries and calculates bond chemical order
        utilizing spatial Euclidean thresholds balanced against standard atomic radii.
        """
        ids = list(self.atoms.keys())
        for i in range(len(ids)):
            for j in range(i + 1, len(ids)):
                id1, id2 = ids[i], ids[j]
                key = tuple(sorted((id1, id2)))
                
                # Never override active rotatable paths designated by kinematic BRANCH entries
                if key in self._rotatable_edges:
                    continue

                c1 = self.atoms[id1]["coords"]
                c2 = self.atoms[id2]["coords"]
                dist = math.dist(c1, c2)

                t1 = self.atoms[id1]["type"]
                t2 = self.atoms[id2]["type"]

                # Aromaticity Isolation Heuristic
                if t1 == "A" and t2 == "A" and (0.4 < dist < 1.50):
                    self.graph.add_edge(id1, id2, type="aromatic")
                    continue

                # Carbon-Carbon Distance Rules
                if t1 in ("C", "A") and t2 in ("C", "A"):
                    if 1.15 <= dist <= 1.27:
                        self.graph.add_edge(id1, id2, type="triple")
                    elif 1.28 <= dist <= 1.36:
                        self.graph.add_edge(id1, id2, type="double")
                    elif 1.37 <= dist <= 1.60:
                        self.graph.add_edge(id1, id2, type="single")
                    continue

                # Carbon-Oxygen / Carbon-Nitrogen Double Bond Rule
                if (t1 in ("C", "A") and t2 in ("O", "OA", "N", "NA")) or (t2 in ("C", "A") and t1 in ("O", "OA", "N", "NA")):
                    if dist <= 1.27:
                        self.graph.add_edge(id1, id2, type="double")
                        continue

                # Generic Fallback Boundary Calculation
                r1 = COVALENT_RADII.get(t1, 0.80)
                r2 = COVALENT_RADII.get(t2, 0.80)
                cutoff = r1 + r2 + 0.45

                if 0.4 < dist < cutoff:
                    self.graph.add_edge(id1, id2, type="single")

    def generate_summary(self) -> None:
        """Outputs comprehensive data analytics logs directly to stdout."""
        g = self.graph
        sep = "=" * 75
        print(f"\n{sep}")
        print(f"PDBQT INFRASTRUCTURE SUMMARY : {os.path.basename(self.filepath)}")
        print(sep)
        print(f"  Total Parsed Atoms : {len(self.atoms)}")
        print(f"  Graph Topology Nodes : {g.number_of_nodes()}")
        print(f"  Graph Total Edges    : {g.number_of_edges()}")
        print(f"  TORSDOF Value        : {self.torsdof}")
        print(f"  Kinematic Rotatables : {len(self._rotatable_edges)}")

        # Count detected bond types
        bond_types: dict[str, int] = {}
        for _, _, data in g.edges(data=True):
            b_type = data.get("type", "single")
            bond_types[b_type] = bond_types.get(b_type, 0) + 1

        print("\n  Deducer Calculated Bond Orders:")
        for b_name, b_count in bond_types.items():
            print(f"    - {b_name.capitalize()} Bonds: {b_count}")

        print(sep)

    def plot_molecular_graph(self, output_path: str) -> None:
        """Renders the topology graph and applies advanced style sheets."""
        if not self.atoms:
            raise RuntimeError("Graph mapping halted: No atomic properties parsed.")

        # Wipe active figure state clean to secure multi-file rendering isolation
        plt.clf()
        plt.close('all')

        fig, ax = plt.subplots(figsize=(14, 11))
        fig.patch.set_facecolor("#121222")  # Deep Matte Midnight Blue Background
        ax.set_facecolor("#121222")

        # Establish physical ring optimization geometry
        pos = nx.kamada_kawai_layout(self.graph)

        # Draw Node Color array using matching CPK maps
        node_colors = [ELEMENT_COLORS.get(self.atoms[n]["type"], "#00FFFF") for n in self.graph.nodes()]

        # Distribute Edge color arrays and custom width metrics based on derived bond order
        edge_colors, edge_widths, edge_styles = [], [], []
        for u, v, data in self.graph.edges(data=True):
            b_type = data.get("type", "single")
            if b_type == "rotatable":
                edge_colors.append("#FF3344")  # Vibrant Crimson Key
                edge_widths.append(4.5)
                edge_styles.append("solid")
            elif b_type == "aromatic":
                edge_colors.append("#77AADD")  # Aromatic Ribbon Cyan Blue
                edge_widths.append(2.5)
                edge_styles.append("solid")
            elif b_type == "double":
                edge_colors.append("#FFAA00")  # Amber Double Bond
                edge_widths.append(3.0)
                edge_styles.append("solid")
            elif b_type == "triple":
                edge_colors.append("#9B5DE5")  # Purple Triple Bond
                edge_widths.append(4.0)
                edge_styles.append("solid")
            else:
                edge_colors.append("#667788")  # Muted Structural Single Covalent Bond
                edge_widths.append(1.5)
                edge_styles.append("solid")

        # Render Nodes
        nx.draw_networkx_nodes(
            self.graph, pos,
            ax=ax,
            node_color=node_colors,
            node_size=550,
            edgecolors="none"
        )

        # Render Edges
        nx.draw_networkx_edges(
            self.graph, pos,
            ax=ax,
            edge_color=edge_colors,
            width=edge_widths,
            style=edge_styles,
            alpha=0.9
        )

        # Render Atom Contrast Typography Labels
        labels = {n: f"{self.atoms[n]['name']}\n({n})" for n in self.graph.nodes()}
        nx.draw_networkx_labels(
            self.graph, pos,
            ax=ax,
            labels=labels,
            font_size=7,
            font_color="#FFFFFF",
            font_weight="bold",
            font_family="sans-serif"
        )

        # Construct Contextual Dynamic Custom Map Legend
        legend_handles = [
            mpatches.Patch(color="#667788", label="Single Covalent Bond"),
            mpatches.Patch(color="#FFAA00", label="Deducer Double Bond"),
            mpatches.Patch(color="#9B5DE5", label="Deducer Triple Bond"),
            mpatches.Patch(color="#77AADD", label="Inferred Aromatic Bond"),
            mpatches.Patch(color="#FF3344", label="Active Rotatable Axis (BRANCH)"),
        ]
        
        # Append only localized present element definitions into legend swatch
        present_types = {self.atoms[n]["type"] for n in self.graph.nodes()}
        for e_type in sorted(present_types):
            color = ELEMENT_COLORS.get(e_type, "#00FFFF")
            legend_handles.append(mpatches.Patch(color=color, label=f"Element: {e_type}"))

        ax.legend(
            handles=legend_handles,
            loc="upper left",
            fontsize=8,
            framealpha=0.2,
            facecolor="#050510",
            edgecolor="#333355",
            labelcolor="#FFFFFF"
        )

        ax.set_title(
            f"Kinematic Blueprint Map: {os.path.basename(self.filepath)}\n"
            f"Nodes: {len(self.atoms)}  |  Bonds: {self.graph.number_of_edges()}  |  "
            f"Torsional Axes: {len(self._rotatable_edges)}  |  TORSDOF: {self.torsdof}",
            fontsize=12,
            fontweight="bold",
            color="#FFFFFF",
            pad=15
        )
        
        plt.axis("off")
        plt.tight_layout()

        fig.savefig(output_path, dpi=300, bbox_inches="tight", facecolor=fig.get_facecolor())
        plt.close(fig)
        print(f"\n[SUCCESS] Custom molecular graph blueprint rendered:\n -> {output_path}\n")


# ─────────────────────────────────────────────────────────────
# Execution & Runtime Orchestration Slices
# ─────────────────────────────────────────────────────────────

def _launch_file_browser() -> str:
    """Invokes system GUI prompt loop to acquire input asset target paths."""
    root = tk.Tk()
    root.withdraw()
    
    # Configure context directory fallback checks
    initial_dir = r"C:\Users\USER\Documents\pdbqt-topology-deducer"
    if not os.path.isdir(initial_dir):
        initial_dir = os.getcwd()
        
    chosen_path = filedialog.askopenfilename(
        initialdir=initial_dir,
        title="Open Target PDBQT Ligand File",
        filetypes=[("PDBQT Molecular Assets", "*.pdbqt"), ("All Files", "*.*")]
    )
    root.destroy()
    return chosen_path


def main() -> None:
    parser_args = argparse.ArgumentParser(
        description="Extract architecture matrix parameters and deduce structural bond metrics from PDBQT targets."
    )
    parser_args.add_argument(
        "file", nargs="?", default=None,
        help="Path parameters pointing directly to target .pdbqt file. Leave blank to activate window browser."
    )
    parser_args.add_argument(
        "--no-hydrogens", action="store_true",
        help="Filters out hydrogen types from being integrated into final graph matrix configurations."
    )
    parser_args.add_argument(
        "--output", default=None,
        help="Custom output target destination path string for image exports."
    )
    args = parser_args.parse_args()

    # Route initialization path check parameters
    if args.file:
        resolved_filepath = args.file
    else:
        try:
            resolved_filepath = _launch_file_browser()
        except Exception:
            parser_args.error("Local window UI failed to initialize. Pass target parameters explicitly via CLI strings.")

    if not resolved_filepath:
        print("Pipeline aborted: File browser terminated without explicit asset selection selection.")
        sys.exit(0)

    # Route and define image string targets
    if args.output:
        final_output_path = args.output
    else:
        file_stem = os.path.splitext(os.path.basename(resolved_filepath))[0]
        final_output_path = os.path.join(os.path.dirname(resolved_filepath), f"{file_stem}_network.png")

    # Run Execution Block
    try:
        pipeline = PDBQTParser(resolved_filepath, include_hydrogens=not args.no_hydrogens)
        pipeline.parse()
        pipeline.generate_summary()
        pipeline.plot_molecular_graph(final_output_path)
    except Exception as error_msg:
        print(f"\n[CRITICAL FAULT] Execution halted by pipeline boundary constraints: {error_msg}")
        sys.exit(1)


if __name__ == "__main__":
    main()
