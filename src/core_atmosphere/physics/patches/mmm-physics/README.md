# CheMPAS-A patches to MMM-physics

MMM-physics is an external pinned in `src/core_atmosphere/Externals.cfg`. The
pin is tag `20250616-MPASv8.3`, revision
`a4baf7f3243d1db0dbc5f63473f895bdbdc05c30`. `checkout_externals` fetches it
into `physics_mmm/`.

The MICM gas PBL and convective transports need
quantities that MMM-physics computes but does not export. The patches here add
those exports. `../../apply_mmm_patches.sh` applies them, and the physics Makefile
runs it before it builds MMM-physics.

`checkout_externals` skips every external, with only a warning, while any
external has local changes. The Makefile therefore runs
`apply_mmm_patches.sh --revert` before `checkout_externals`, which restores the
pinned files and a clean external, and applies the patches again afterwards.
When an external has not changed, the re-patched file keeps its earlier
modification time, so it is not recompiled. The script keeps that time in the
external's git directory.

The script checks each target file's SHA-256 against `MANIFEST`:

- the pinned original: the patch is applied, and the result is checked
  against the recorded patched hash;
- the patched hash: nothing is done;
- anything else: it stops, and prints how to discard local edits.

An MMM-physics update in `Externals.cfg` is therefore checked out, and the
build then fails loudly until the patch and `MANIFEST` are refreshed.
The preferred long-term route is the same export upstream, in a versioned
MMM-physics release recorded in `Externals.cfg`. The patches can then be
removed.

| Patch | Change |
| --- | --- |
| `bl_ysu-export-xkzq.patch` | Adds the optional `intent(out)` argument `xkzqx(its:,:)` to `bl_ysu_run`. It holds the exchange coefficient [m² s⁻¹] that YSU's moisture and passive-tracer (`qmix`) solve uses at the interface between layers k and k+1: `xkzh` above the PBL top, and the entrainment-zone adjustment applied. When the argument is absent, results are unchanged. |
| `bl_mynn_subroutines-export-plumes.patch` | Makes the number of MYNN updraft plumes a public parameter, `mynn_edmf_nup` (8, the value `DMP_mf` already used), and adds the optional `intent(out)` arguments `aw_up(kts:kte,1:nup)` and `ent_up(kts:kte,1:nup)` to `DMP_mf`. For each plume, `aw_up(k,i)` is `UPA*UPW*Psig_w` [m s⁻¹] on the top face of layer k after the flux limiter, so that summing `rhoz*aw_up` over plumes gives MYNN's `s_aw(k+1)`. It is zero where the scheme does not transport. `ent_up(k,i)` is the fraction `ENT*dz` that mixes the plume with layer k, and is set only where the plume leaves layer k through its top face. Likewise it makes the number of downdrafts public, `mynn_edmf_ndown` (5), and adds `aw_dn(kts:kte,1:ndown)` and `ent_dn(kts:kte,1:ndown)` to `DDMF_JPL`. `aw_dn(k,j)` is `DOWNA*(-DOWNW)` [m s⁻¹], the downward speed on the bottom face of layer k, where MYNN's `sd_aw(k)` stores it. `ent_dn(k,j)` is `ENT*dz`, set only where the downdraft passes through layer k. Other results are unchanged. |
| `bl_mynn-export-plumes.patch` | Adds the optional `intent(out)` arguments `edmf_aw_up`, `edmf_ent_up`, `edmf_aw_dn` and `edmf_ent_dn` (`its:,kts:,:`) to `bl_mynn_run`, filled from `DMP_mf` and `DDMF_JPL` and zero when the scheme is off. It also makes `bl_mynn` re-export `mynn_edmf_nup` and `mynn_edmf_ndown`. When the arguments are absent, results are unchanged. |
| `cu_ntiedtke-export-plumes.patch` | Adds optional `intent(out)` arguments to `cu_ntiedtke_run` holding new Tiedtke's final plumes, taken at the end of `cumastrn`, after the final mass-flux scaling and the detrainment fix-up. Per column: `ldcum`, `lddraf`, `kctype`, `kcbot`, `kctop` and `kdtop`. Per column and level `jk`, which counts from the top: `pmfu >= 0` and `pmfd <= 0` [kg m⁻² s⁻¹] on the top face of layer `jk`; `pmfu_detr`, the updraft detrainment in layer `jk`, and `pmfd_detr`, the downdraft detrainment in layer `jk-1`; `pmfu_entr` and `pmfd_entr`; and `pqu`, `plu` and `pqd`, the updraft vapor, updraft condensate and downdraft vapor on the top face of layer `jk`, specific [kg per kg of moist air]. For these three, `cumastrn`'s `zqd` becomes an argument. Nothing is set unless `ldcum` is present; then `kctype`, `kcbot` and `kctop` are set when they and `kdtop` are present, `lddraf` and `kdtop` when both are, the arrays in pairs (`pmfu` and `pmfd`, the two detrainments, the two entrainments), and `pqu`, `plu` and `pqd` when all three are. When the arguments are absent, results are unchanged. |

`cu_ntiedtke-export-plumes.patch` has two parts:

- Part 1 is Laura Fowler's (NCAR MMM) export, verbatim: commits `051364f`
  and `2da4b02` on branch `gocart2G/cu_ntiedtke` of the fork
  `PACE-DAAQ/MMM-physics`, which MPAS-GOCART2G uses. The fork's base for them,
  `0cfab11`, has our pinned `cu_ntiedtke.F90`. Every argument above but `pqu`,
  `plu` and `pqd` is hers. Her file has SHA-256
  `7bc4e0239d749d8aa023c0978feaab80ae03016bcbcac8932e560ffb03365945`.
- Part 2 is CheMPAS-A's: `pqu`, `plu` and `pqd`, copied inside Fowler's
  `present(ldcum)` block when all three are present. It is also kept alone,
  as a diff against Fowler's file, in
  `cu_ntiedtke-export-plumes.chempas-part.diff`. That diff is not in
  `MANIFEST` and is not applied: the patch already contains it.

Fowler's `pmfu_entr` and `pmfd_entr` are incomplete, and nothing here uses
them: the MPAS wrapper does not request them, and the gas transport takes each
plume's entrainment from continuity. `cumastrn` sets `pmfu_entr` only above
the cloud base (`jk < kcbot`) and leaves zero at and below it, where the
updraft's flux still grows. `pmfd_entr` is set below `kdtop` as
`pmfd(jk) - pmfd(jk-1) - pmfd_detr(jk)`, which has the opposite sign to the
downdraft's entrainment.

The patched file has SHA-256
`62fdc478e9546fae008e7e41010f617d8aea8e34ab711c7325c692abac6a1b89`.
Reversing Part 2 on it gives Fowler's file. If MMM-physics takes up Fowler's
export, Part 2 alone is the patch against it.

MMM-physics is distributed under the BSD 3-Clause License, Copyright (c) 2022,
National Center for Atmospheric Research. The patches contain portions of its
source. That license applies to them, and its text is in `LICENSE` here (copied
from the pinned revision). Fowler's fork carries the same license. The patched
files keep their original notices.
