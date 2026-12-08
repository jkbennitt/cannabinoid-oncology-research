#!/usr/bin/env python3
# /// script
# requires-python = ">=3.10, <3.13"
# dependencies = [
#     "pymol-open-source-whl==3.2.0.3",
# ]
# ///

import json
import os
from pathlib import Path

os.environ["PYOPENGL_PLATFORM"] = "osmesa"

import pymol

pymol.pymol_argv = ["pymol", "-cq"]
pymol.finish_launching()

from pymol import cmd


def setup_scene_defaults() -> None:
    cmd.bg_color("white")
    cmd.set("ray_opaque_background", 1)
    cmd.set("ray_shadows", 0)
    cmd.set("antialias", 2)
    cmd.set("cartoon_fancy_helices", 1)
    cmd.set("cartoon_smooth_loops", 1)
    cmd.set("stick_radius", 0.18)
    cmd.set("dash_gap", 0.25)
    cmd.set("dash_width", 2.5)
    cmd.set("label_size", 18)
    cmd.set("label_color", "black")
    cmd.set("label_outline_color", "white")


def check_loaded(obj: str) -> None:
    if cmd.count_atoms(obj) == 0:
        raise RuntimeError(f"PyMOL loaded 0 atoms for {obj}")


def render_pocket_selectivity(out_png: Path, pse_dir: Path) -> None:
    cmd.reinitialize()
    setup_scene_defaults()
    cmd.load("data/curated/phase5_structures/6PT0_CNR2_active_agonist_receptor.pdb", "cb2_rec")
    cmd.load("data/curated/phase5_structures/6PT0_CNR2_active_agonist_ligand.pdb", "cb2_lig")
    cmd.load("data/curated/phase5_structures/5XRA_CNR1_active_agonist_receptor.pdb", "cb1_rec")
    cmd.load("data/curated/phase5_structures/9GE2_GPR55_active_agonist_receptor.pdb", "gpr55_rec")
    check_loaded("cb2_rec")
    check_loaded("cb1_rec")
    check_loaded("gpr55_rec")

    cmd.cealign("cb2_rec", "cb1_rec")
    cmd.cealign("cb2_rec", "gpr55_rec")

    cmd.hide("everything")
    cmd.show("cartoon", "cb2_rec or cb1_rec or gpr55_rec")
    cmd.color("marine", "cb2_rec")
    cmd.color("salmon", "cb1_rec")
    cmd.color("forest", "gpr55_rec")
    cmd.set("cartoon_transparency", 0.65, "cb1_rec or gpr55_rec")
    cmd.set("cartoon_transparency", 0.20, "cb2_rec")

    cmd.show("sticks", "cb2_lig")
    cmd.color("gold", "cb2_lig and elem C")

    cmd.select("drivers", "cb2_rec and resi 110+182+261")
    cmd.show("sticks", "drivers")
    cmd.color("cyan", "drivers and elem C")
    cmd.label("drivers and name CA", "resn+resi")

    cmd.zoom("cb2_lig", 9.0)
    cmd.save(str(pse_dir / "phase5_pocket_selectivity.pse"))
    cmd.png(str(out_png), width=1400, height=1050, dpi=300, ray=1)


def render_complex_pocket(complex_pdb: Path, out_png: Path, pse_path: Path, rec_color: str) -> None:
    cmd.reinitialize()
    setup_scene_defaults()
    cmd.load(str(complex_pdb), "complex")
    check_loaded("complex")

    cmd.hide("everything")
    cmd.select("prot", "complex and polymer")
    cmd.select("lig", "complex and organic")
    cmd.show("cartoon", "prot")
    cmd.color(rec_color, "prot")
    cmd.set("cartoon_transparency", 0.15, "prot")

    cmd.show("sticks", "lig")
    cmd.color("orange", "lig and elem C")
    cmd.util.cnc("lig")

    cmd.select("pocket_res", "byres (prot within 4.2 of lig)")
    cmd.show("sticks", "pocket_res")
    cmd.color("gray80", "pocket_res and elem C")
    cmd.util.cnc("pocket_res")

    cmd.select("drivers", "prot and resi 110+182+261")
    if cmd.count_atoms("drivers") > 0:
        cmd.color("cyan", "drivers and elem C")
        cmd.util.cnc("drivers")
        cmd.label("drivers and name CA", "resn+resi")

    cmd.distance("hbonds", "lig and (elem N or elem O)", "pocket_res and (elem N or elem O)", 3.5)
    cmd.hide("labels", "hbonds")
    cmd.color("yellow", "hbonds")

    cmd.zoom("lig", 7.5)
    cmd.save(str(pse_path))
    cmd.png(str(out_png), width=1400, height=1050, dpi=300, ray=1)


def render_gpr55_cofold(cofold_pdb: Path, out_png: Path, pse_path: Path) -> None:
    cmd.reinitialize()
    setup_scene_defaults()
    cmd.load("data/curated/phase5_structures/9GE2_GPR55_active_agonist_receptor.pdb", "exp_9ge2")
    cmd.load(str(cofold_pdb), "cofold")
    check_loaded("exp_9ge2")
    check_loaded("cofold")

    cmd.cealign("exp_9ge2", "cofold")
    cmd.hide("everything")
    cmd.select("cf_prot", "cofold and polymer")
    cmd.select("cf_lig", "cofold and organic")
    cmd.show("cartoon", "exp_9ge2 or cf_prot")
    cmd.color("gray70", "exp_9ge2")
    cmd.set("cartoon_transparency", 0.72, "exp_9ge2")
    cmd.set("cartoon_transparency", 0.35, "cf_prot")
    cmd.spectrum("b", "red_yellow_cyan_blue", "cf_prot", minimum=50, maximum=95)

    cmd.show("sticks", "cf_lig")
    cmd.color("magenta", "cf_lig and elem C")
    cmd.util.cnc("cf_lig")

    cmd.select("pocket", "byres (cf_prot within 3.6 of cf_lig)")
    cmd.show("sticks", "pocket")
    cmd.set("label_position", "[0, 0, 2.5]")
    cmd.label("pocket and name CA", "resn+resi")

    cmd.zoom("cf_lig", 8.5)
    cmd.save(str(pse_path))
    cmd.png(str(out_png), width=1400, height=1050, dpi=300, ray=1)


def main() -> None:
    s5b = json.loads(Path("data/curated/5b_docking_rankings.json").read_text(encoding="utf-8"))
    s5c = json.loads(Path("data/curated/5c_cofolding_plif.json").read_text(encoding="utf-8"))

    cands = [c for c in s5b["candidates"] if c["cb2_active_strain_pass"]]
    gbm1 = min([c for c in cands if c.get("gbm_structural_rank") is not None], key=lambda c: c["gbm_structural_rank"])
    brca1 = min([c for c in cands if c.get("brca_structural_rank") is not None], key=lambda c: c["brca_structural_rank"])

    gbm_pdb = Path(f"data/curated/phase5_structures/md_medoid_MD_CB2_{gbm1['candidate_id']}.pdb")
    if not gbm_pdb.is_file():
        gbm_pdb = Path(f"data/curated/phase5_structures/docked_CNR2_active_agonist__{gbm1['candidate_id']}.pdb")

    periph_pdb = Path(f"data/curated/phase5_structures/md_medoid_MD_CB2_{brca1['candidate_id']}.pdb")
    if not periph_pdb.is_file():
        periph_pdb = Path(f"data/curated/phase5_structures/docked_CNR2_active_agonist__{brca1['candidate_id']}.pdb")

    gpr55_entries = [e for e in s5c["complexes"] if e["receptor_symbol"] == "GPR55" and e["role"] != "structural_positive_control"]
    top_gpr55 = max(gpr55_entries, key=lambda e: e["iptm"]) if gpr55_entries else s5c["complexes"][0]

    fig_dir = Path("dossiers/figures")
    pse_dir = Path(".scratch/phase5/pymol")
    fig_dir.mkdir(parents=True, exist_ok=True)
    pse_dir.mkdir(parents=True, exist_ok=True)

    render_pocket_selectivity(fig_dir / "phase5_pocket_selectivity_cb2_cb1_gpr55.png", pse_dir)
    render_complex_pocket(
        gbm_pdb,
        fig_dir / "phase5_top_gbm_cb2_complex.png",
        pse_dir / "phase5_top_gbm_cb2_complex.pse",
        "marine",
    )
    render_complex_pocket(
        periph_pdb,
        fig_dir / "phase5_top_peripheral_cb2_complex.png",
        pse_dir / "phase5_top_peripheral_cb2_complex.pse",
        "teal",
    )
    render_gpr55_cofold(
        Path(top_gpr55["cofolded_pdb_relpath"]),
        fig_dir / "phase5_gpr55_boltz2_cofold.png",
        pse_dir / "phase5_gpr55_boltz2_cofold.pse",
    )
    print("PHASE5E_PYMOL_OK figures=4")
    cmd.quit()


if __name__ == "__main__":
    main()
