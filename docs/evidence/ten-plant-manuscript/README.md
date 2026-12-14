# Replaying the ten-plant manuscript panels

This is the historical cleanup comparison package. The current designated candidate and independently qualified reconstruction are documented in the [all-maize publication record](../all-maize-publication/README.md). The records below retain their original release identities and manuscript scope.

Use scientific release `2026-12-07-ten-plant-cleanup`, manifest SHA-256 `608e7fde32b48e26bb7fe2c7337be7f0c219ae8ab0a42c3a7cb640349b1810a3`, and ten-plant run `deed24c3046dd8c8`. The historical [panel report](PANEL-REPRODUCTION.md) contains the figures, their values, contributor identities and the annotation-transfer comparison. For that run, native and PHP each passed all 150 prepared browser executions. The strict landing comparison failed on the order of 14 datasets and eight RBCS family loci. A separately executed scientific API comparison passed. These results belong to the archived source commit `36dfc2c15a301a877c1549a87ed31480c4220812`. [Strict failure record](reported-failures.json) · [Scientific API result](paired-science.json) · [Run inventory](run.json)

The clean candidate `32fd1d575721d0468e4bfa4bb452fe4d83034987` passed both complete prepared browser matrices, the strict landing and backend comparison, the independent scientific API replay and both readers' panel replays. The new alignment PNGs differ from the historical capture. [Qualification receipts, environment records and comparison details](qualification-32fd1d5/README.md)

The public documentation integration at `561e92a` also passed both complete browser matrices, strict backend parity and independent panel and scientific replays. [Integration qualification](qualification-561e92a/README.md)

## Verify the deposited evidence

Run commands from the repository root with the [paper environment](../../developer/setup-and-build.md#install). The panel and workbook check runs directly from this checkout. For the optional archive check, request the original source tar for commit `36dfc2c` from the [release custodian](../../../README.md#contact) and set `original_source` to its path.

```bash
python scripts/verify_ten_plant_panel_files.py
```

With the historical source archive:

```bash
printf '%s  %s\n' aa6aafdd4b75f9d02ee218bfd12aca136ebdc9ea91b0f90f95dd2c41474bf739 \
  "$original_source" | sha256sum -c -
```

The first command checks the report, panels, scientific summaries and environment records against the original inventory, and the deposited `bez` workbook against the scientific input register. The second checks the original archive bytes. A new archive of the public checkout will have a different digest. The [frozen panel values](panel-values.json) record request bodies, observation IDs, eligibility, source filenames, digests and printed statistics.

## Obtain the study inputs

The [deposited Bezrutczyk workbook](../../bezrutczyk-reanalysis/README.md) supplies WIMP's reanalysis. For the other datasets, download each publication's supplement or linked data deposit. Follow the exact input filename and SHA-256 in [panel-values.json](panel-values.json). Preserve the downloaded bytes when arranging the files under the recorded relative paths. A changed file must be identified before reporting an exact replay.

| Dataset in the explorer | Input used by WIMP | Source |
| --- | --- | --- |
| `bez` | Deposited `Bezrutczyk_2021_re-analysis.xlsx`, sheet `Data_BS_vs_M` | [WIMP reanalysis](../../bezrutczyk-reanalysis/README.md) · [Bezrutczyk et al.](https://doi.org/10.1093/plcell/koaa055) |
| `borba_10h` | Borba workbook, `Supp_Table2` and `Supp_Table3` | [Borba et al.](https://doi.org/10.1093/plphys/kiad447) |
| `calace` | Calace workbook, `Perseus output` and `Raw data` | [Calace et al.](https://doi.org/10.1093/jxb/erab381) |
| `chote_rna`, `chote_ribo` | Shared S12 with S13 for RNA and S5 for ribosome profiling | [Chotewutmontri and Barkan](https://doi.org/10.1093/plphys/kiab272) |
| `denton` | Denton compilation, `Denton_2016` | [Denton et al.](https://doi.org/10.1093/jxb/erw463) · [Dryad deposit](https://doi.org/10.5061/dryad.tf6q6) |
| `john` | `John_2014` in the Denton compilation | [John et al.](https://doi.org/10.1104/pp.114.238667) · [Denton deposit](https://doi.org/10.5061/dryad.tf6q6) |
| `tausta_p9cm` | `Tausta_2014` in the Denton compilation, Section 14 | [Tausta et al.](https://doi.org/10.1093/jxb/eru152) · [Denton deposit](https://doi.org/10.5061/dryad.tf6q6) |
| `doring` | Sorghum supplemental workbook, `Tabelle1` | [Döring et al.](https://doi.org/10.1093/jxb/erw041) |
| `emms` | Expression Atlas TPM matrix, recorded as `Emms et al 2016 .tpmss.tsv` | [Emms et al.](https://doi.org/10.1093/molbev/msw057) |
| `friso` | `152694supplemental_tables-submit.xls`, `Supplemental-table_3` | [Friso et al.](https://doi.org/10.1104/pp.109.152694) |
| `majeran08` | Revised supplemental workbook, `supplemental table 7` | [Majeran et al.](https://doi.org/10.1074/mcp.M800016-MCP200) |
| `nix2026_ribaq_hl`, `nix2026_ribaq_ml` | `Supplementary_Tables_S1-S17.xlsx`, tables S1, S2, S6 and S17 | Obtain the matching supplement from Nix, Ermakova and Furbank. The [dataset register](../../publication-planning/DATASET_RIGHTS_WORKSHEET.csv) currently gives no DOI for this workbook. |

The 17 recorded inputs include study files, reference maps and derived relationship records. Supply each local root containing those relative paths. The deposited workbook is under `docs/bezrutczyk-reanalysis/`. For full input verification, copy it to the recorded `Datasets/Bezrytczyk et al 2021/` path beneath a local input root.

```bash
python scripts/verify_ten_plant_panel_files.py --input-root . \
  --input-root "$study_inputs" --input-root "$reference_inputs" --input-root "$release"
```

## Reproduce the panel values, figures and scientific comparison

Set `release` to the unpacked scientific release. Set `native` and `php` to distinct loopback origins serving the installed wheel and restored PHP delivery for that release. Use the [release handoff](../../developer/releases.md) to prepare them. Resolve the web dependencies and install Chromium with the same Playwright installation as the frontend before rendering.

```bash
work=$(mktemp -d)
python scripts/replay_ten_plant_panels.py \
  --origin "$native" --release "$release" --output "$work/native-panels"
node scripts/render_ten_plant_panels.mjs --origin "$native" --output "$work/native-figures"
python scripts/replay_ten_plant_science.py --release "$release" \
  --native-origin "$native" --php-origin "$php" --output "$work/scientific-api.json"
```

The panel replay checks PetC's 19 contributing observations, dataset and study summaries, the John abundance points, the Majeran contributor selection and the direct orthologue in OG0017354. The renderer exports the three SVG figures and captures the alignment viewport. Browser and font versions can affect image bytes. The scientific comparison runs independently and checks both CSV selection replays. Its report records that landing parity was outside this invocation.

For exact-byte replay of the historical responses, obtain the original `panel-captures/` directory and run

```bash
work=$(mktemp -d)
python scripts/replay_ten_plant_panels.py \
  --captures "$handoff/panel-captures" --output "$work/original-panels"
```

## Original release-host scripts and candidate qualification

The checked-in replay tools are maintained implementations. For the original five host scripts, request the following members of the run archive for commit `36dfc2c` from the release custodian through the [contact address](../../../README.md#contact). Use the same route for any missing scientific archive, SQL or serving assets listed in [delivery-inputs.json](delivery-inputs.json). Identify the release ID, manifest digest and required member paths in the request.

| Historical archive member | Checked-in procedure |
| --- | --- |
| `qualification/capture-panels.py` | [Capture responses and replay panel values](../../../scripts/replay_ten_plant_panels.py) |
| `qualification/render-panels.cjs` | [Export SVGs and capture the alignment](../../../scripts/render_ten_plant_panels.mjs) |
| `qualification/compare-science.py` | [Run the paired scientific checks](../../../scripts/replay_ten_plant_science.py) |
| `qualification/prepare-php.py` | [Prepare the release-specific serving archive and SQL](../../developer/releases.md#package-a-release) |
| `qualification/qualify-php.py` | [Restore in isolation and qualify both readers](../../developer/releases.md#check-a-release-before-serving-it) |

Run `python scripts/verify_ten_plant_panel_files.py --original-scripts "$handoff/qualification"` to authenticate those five files before execution. Their sizes and digests are in the [historical inventory](run.json).

For another manuscript candidate, build its wheel and both independently baked serving trees from one clean commit. Verify both prepared browser receipts and run the [strict paired comparator](../../../scripts/compare_qualified_candidate.py) on that delivery. Archive the passing comparison, commit, manifest digest, resolved environments and original failure record together. The receipts above qualify commit `32fd1d5` against the specified cleanup manifest.
