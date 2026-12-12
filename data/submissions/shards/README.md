# Volunteer Shard Result Submissions (`CC-BY 4.0` / `permissive_core`)

> **Research & Preclinical Hypothesis Generation Only (`evidence_tier: in_silico` | `license_lane: permissive_core`):** Submitted shard results are computational predictions for experimental wet-lab prioritization and are not medical advice or clinical protocols.

## Directory Convention

```text
data/submissions/shards/
  <shard_id>/
    <YYYYMMDD>_<github_handle>_<short_run_tag>/
      result_bundle.json
      poses/                  (for CPU AutoDock Vina / Smina docking shards)
        <task_id>_out.pdbqt
      structures/             (optional PDB artifacts for GPU Boltz-2 / OpenMM shards)
```

Every submission is validated automatically by `cannabis-onc verify-shard-results` in CI and reviewed by the repository maintainer (`@jkbennitt`) before merge. See [docs/VOLUNTEER_QUICKSTART.md](../../../docs/VOLUNTEER_QUICKSTART.md) and [CONTRIBUTING.md](../../../CONTRIBUTING.md) for instructions.
