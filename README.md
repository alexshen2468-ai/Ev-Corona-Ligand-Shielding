# Ev-Corona-Ligand-Shielding

Analytical threshold and spherical Monte-Carlo simulation utilities for evaluating steric shielding of surface-displayed targeting ligands by adsorbed protein coronas on extracellular vesicles (EVs).

## Positioning & Scope
- **Computational / biophysical model**: models geometric steric occlusion on a spherical membrane using analytical expressions and uniform spherical surface sampling.
- **Not a biological or clinical predictor**: results reflect idealised geometric assumptions rather than *in vivo* biodistribution, receptor-ligand binding affinity, or experimentally calibrated plasma/serum behaviour.
- **Companion repository**: [`exosome-retention-pk-model`](https://github.com/alexshen2468-ai/exosome-retention-pk-model) covers coupled compartment pharmacokinetic and retention dynamics.

## Core Assumptions
- **Geometry & sampling**: EVs are treated as spheres; molecule centres are sampled uniformly on the sphere surface (`phi ~ U[0, 2*pi)`, `z ~ U[-1, 1]`) and represented as spherical caps derived from projected area.
- **Steric shielding**: under the strict/binary metric, a ligand is counted as shielded if its cap overlaps any adsorbed corona protein cap; under fractional area sampling, uncovered ligand footprint area is evaluated on the surface.
- **Excluded effects**: ligand clustering, dynamic corona exchange/remodelling, proteolysis, membrane curvature/fluidity effects, and downstream cellular/tissue clearance are outside the current scope.

## Planned Usage
- Evaluate closed-form accessible ligand fraction (`ALF`) and critical corona coverage thresholds across ligand sizes (`S_ligand / S_corona`) and vesicle diameters.
- Run reproducible Monte-Carlo checks with fixed random seeds and `numpy` / `scipy`.