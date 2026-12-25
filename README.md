# Stress tensor of slabs with PSOLVER ANALYTIC

Test cases for a CP2K pull request. For slabs (periodic in two directions), `PSOLVER ANALYTIC` and `PSOLVER MT` cut off the Coulomb interaction in the vacuum direction: K(G) = 4π/G² (1 − q), q = cos(G_z L/2) exp(−G_∥ L/2), with the cell height L and the in-plane part G_∥ of G. In the current CP2K master the analytical stress with ANALYTIC uses the stress formula of the crystal kernel 4π/G², which is wrong for the slab kernel (MT has the right strain derivative). Energies and forces are right. The error decays like exp(−πL/a) (a: longest in-plane cell length): it is small for a small in-plane cell with a lot of vacuum and large for wide, flat cells.

- `inputs/<slab>_<solver>.inp`: every slab with `ANALYTIC`, `MT` and, for comparison, `PERIODIC` (PERIODIC XYZ, the same cell as a crystal). `RUN_TYPE DEBUG` with DX 0.001 compares the analytical stress with finite differences.
- `outputs/master/`: the current CP2K master. `outputs/pull_request/`: the same commit with the pull request. `outputs/step_DX/`: smaller finite-difference steps. `outputs/force_field/`: slabs with a force field (Ewald sum). All outputs are packed with gzip.
- `scripts/make_inputs.py`: writes the inputs. `scripts/table.py`: makes the table below.
- `slab_stress.patch`: the change to CP2K.

The runs used 2 MPI ranks with 2 OpenMP threads each (4 ranks with 2 threads for the 3×3 and 4×4 cells) on Noctua 2. Most pull-request runs were made before the last change of the patch, which only brought back the stop of MT for a tilted third cell vector; the slabs `polyacetylene_L10`, `water_7x8_L06` and `water_7x8_L10_tilted_C` were run again with the final version, with the same stress.

## Test cases

22 slabs: H₂O, polyacetylene, graphene, hBN, MoS₂ and NaCl; narrow and wide in-plane cells; cell heights L from 6 to 20 Å; vacuum along x, y and z; one oblique in-plane cell; one cell whose third vector is tilted against the slab normal; GPW, GAPW and GFN1-xTB. They were chosen by hand and none was removed. The heights 6 and 8 Å and the tilted cell were added after the first runs.

## Table of all test cases

Stress as `pv_virial` in Ha. "Largest stress component": the largest in-plane component of the finite-difference stress (ANALYTIC, pull request), to judge the size of the errors. The six other columns give, for each solver and build, the largest difference between the analytical stress and finite differences over the in-plane components. "stops": the run ends with an error message.

| Slab | Largest stress component | ANALYTIC, current CP2K master | ANALYTIC, pull request | MT, current CP2K master | MT, pull request | PERIODIC XYZ, current CP2K master | PERIODIC XYZ, pull request |
|---|---|---|---|---|---|---|---|
| MoS2_1x1_L15 | 0.0202 | 3.8e-06 | 3.8e-06 | 3.8e-06 | 3.8e-06 | 1.0e-07 | 1.0e-07 |
| MoS2_3x3_L12 | 0.2437 | 4.2e-05 | 4.2e-05 | 4.2e-05 | 4.2e-05 | 5.8e-07 | 5.8e-07 |
| NaCl_two_layers_L16 | 0.0965 | 1.0e-05 | 1.0e-05 | 1.0e-05 | 1.0e-05 | 9.0e-07 | 9.0e-07 |
| graphene_1x1_L10 | 0.0481 | 5.5e-06 | 5.5e-06 | 5.5e-06 | 5.5e-06 | 3.4e-07 | 3.4e-07 |
| graphene_4x4_L10 | 0.5025 | 8.1e-05 | 8.1e-05 | 8.1e-05 | 8.1e-05 | 6.7e-07 | 6.7e-07 |
| hBN_1x1_L15 | 0.0719 | 4.7e-06 | 4.7e-06 | 4.7e-06 | 4.7e-06 | 3.0e-07 | 3.0e-07 |
| hBN_4x4_L10 | 0.6274 | 2.3e-04 | 2.3e-04 | 2.3e-04 | 2.3e-04 | 1.2e-07 | 1.2e-07 |
| polyacetylene_L10 | 0.0951 | 2.8e-04 | 5.1e-06 | 5.1e-06 | 5.1e-06 | 1.9e-07 | 1.9e-07 |
| polyacetylene_L15 | 0.0951 | 1.2e-05 | 3.0e-06 | 3.0e-06 | 3.0e-06 | 2.1e-07 | 2.1e-07 |
| polyacetylene_L20 | 0.0951 | 5.4e-06 | 5.4e-06 | 5.4e-06 | 5.4e-06 | 3.4e-07 | 3.4e-07 |
| water_7x8_L06 | 0.0123 | 4.2e-04 | 7.8e-07 | 7.8e-07 | 7.8e-07 | 6.5e-09 | 6.5e-09 |
| water_7x8_L08 | 0.0123 | 9.3e-05 | 7.8e-07 | 7.8e-07 | 7.8e-07 | 3.4e-09 | 3.4e-09 |
| water_7x8_L10 | 0.0122 | 1.9e-05 | 7.8e-07 | 7.8e-07 | 7.8e-07 | 4.3e-09 | 4.4e-09 |
| water_7x8_L10_GFN1-xTB | 0.0191 | 7.6e-07 | 2.1e-06 | 2.1e-06 | 2.1e-06 | 3.8e-09 | 3.8e-09 |
| water_7x8_L10_tilted_C | 0.0122 | 1.9e-05 | 7.8e-07 | stops | stops | 3.6e-09 | 3.7e-09 |
| water_7x8_L15 | 0.0122 | 8.9e-07 | 7.9e-07 | 7.9e-07 | 7.9e-07 | 3.3e-08 | 3.3e-08 |
| water_7x8_L15_GAPW | 0.0125 | 9.7e-07 | 8.6e-07 | 8.6e-07 | 8.6e-07 | 7.2e-07 | 7.2e-07 |
| water_7x8_L15_GFN1-xTB | 0.0190 | 4.5e-08 | 9.9e-08 | 9.9e-08 | 9.9e-08 | 3.7e-09 | 3.7e-09 |
| water_7x8_L15_oblique | 0.0119 | 8.5e-07 | 7.8e-07 | 7.8e-07 | 7.8e-07 | 2.8e-08 | 2.8e-08 |
| water_7x8_L15_vacuum_x | 0.0122 | 8.9e-07 | 7.9e-07 | 7.9e-07 | 7.9e-07 | 3.4e-08 | 3.3e-08 |
| water_7x8_L15_vacuum_y | 0.0122 | 8.9e-07 | 7.9e-07 | 7.9e-07 | 7.9e-07 | 3.3e-08 | 3.3e-08 |
| water_7x8_L20 | 0.0122 | 3.9e-07 | 3.9e-07 | 3.9e-07 | 3.9e-07 | 6.3e-09 | 6.4e-09 |

Current CP2K master: analytical stress of ANALYTIC agrees with MT within 1E-8 Ha in 4 of 21 slabs. Not: MoS2_3x3_L12, NaCl_two_layers_L16, graphene_4x4_L10, hBN_4x4_L10, polyacetylene_L10, polyacetylene_L15, polyacetylene_L20, water_7x8_L06, water_7x8_L08, water_7x8_L10, water_7x8_L10_GFN1-xTB, water_7x8_L15, water_7x8_L15_GAPW, water_7x8_L15_GFN1-xTB, water_7x8_L15_oblique, water_7x8_L15_vacuum_x, water_7x8_L15_vacuum_y

Pull request: analytical stress of ANALYTIC agrees with MT within 1E-8 Ha in 21 of 21 slabs. Not: none

In the 21 slabs whose third cell vector is normal to the slab, ANALYTIC and MT have the same energy, also under in-plane strain, so their analytical stress must agree. The two lines below the table count the slabs in which it agrees within 1E-8 Ha with the analytical stress of MT. The differences with the current CP2K master are 1E-8 to 4.2E-4 Ha.

## What remains against finite differences

The error of the finite differences themselves, proportional to DX². For the stress of slabs with GPW and GAPW, DX is a strain without unit (0.001 = 0.1 %). `outputs/step_DX/`, graphene 4×4: 8.1E-5 Ha at DX 0.001, 2.1E-5 Ha at 0.0005, 4.0E-6 Ha at 0.0002.

## Known limits, not part of this pull request

- xTB and force fields (Ewald sum, `outputs/force_field/`): about 1E-6 to 3E-6 Ha remain for slabs, because the Gaussian term of the Ewald stress (`spme.F`, `pme.F`, `ewald_methods_tb.F`) also assumes K = 4π/G². Before, the two errors partly cancelled: for one xTB slab the error goes from 7.6E-7 to 2.1E-6 Ha and is now equal to MT.
- Third cell vector tilted against the slab normal: both slab kernels lack a term with sin(G_z L/2), so energies depend on the tilt (H₂O, L = 10 Å: 1.2E-5 Ha). MT stops for such cells when the stress is requested, as before.
