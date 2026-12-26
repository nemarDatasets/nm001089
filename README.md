[![DOI](https://img.shields.io/badge/DOI-10.82901%2Fnemar.nm001089-blue)](https://doi.org/10.82901/nemar.nm001089)

# Resting-state EEG data (BIDS)

## Overview

BIDS EEG **derivative** dataset (`DatasetType: derivative`, `BIDS 1.9.0`) mirroring the preprocessed eyes-closed resting-state EEGLAB (`.set`) BIDS release published by Takashi Nakao under the `CC-BY-4.0` OSF child component **`osf.io/aqrns`** (`https://doi.org/10.17605/osf.io/aqrns`, Resting-state EEG data (BIDS)). Because the upstream release resampled the recordings from `1,000 Hz` to `250 Hz`, applied a `1–45 Hz` FIR bandpass filter, and concatenated the three `300-s` eyes-closed resting segments (`EC1`, `EC2`, `EC3`) per participant prior to sharing, this dataset is labelled `derivative`.

- **EEG dataset source component (`SourceDatasets`):** https://osf.io/aqrns (`doi:10.17605/osf.io/aqrns`, `CC-BY-4.0`).
- **Parent OSF project (behavioral data, analysis scripts, and project overview):** https://osf.io/szy4t/ (`doi:10.17605/osf.io/szy4t`).
- **Associated paper:** https://doi.org/10.31234/osf.io/34jhy_v4.

## Source

Takashi Nakao, "Resting-state EEG data (BIDS)", OSF, https://osf.io/aqrns (doi:10.17605/osf.io/aqrns), `CC-BY-4.0`.

## Citation

Takashi Nakao (2025). "Resting-state EEG data (BIDS)" OSF, `doi:10.17605/osf.io/aqrns`, https://osf.io/aqrns. Parent OSF project: `doi:10.17605/osf.io/szy4t`. Associated study: `doi:10.31234/osf.io/34jhy_v4`.

## Source scope and participant count

- **Included from `osf.io/aqrns` (`81` of `81` shared participants):** All `81` concatenated eyes-closed resting-state EEGLAB `.set` recordings (`sub-01` through `sub-81`, `task-rest`, `20.3853` hours total) and the `6` MATLAB analysis scripts (`code/*.m`) from `osf.io/aqrns` are included, together with `derivatives/neuralreport/` quality-control summaries.
- **Relation to the `94` recruited participants in the paper:** As documented in Section 2.1 of the associated paper (`doi:10.31234/osf.io/34jhy_v4`), `94` healthy Japanese university students were recruited, and `13` were excluded by the original authors prior to releasing `osf.io/aqrns` (`5` due to EEG recording errors, `1` due to behavioral recording error, `3` during EEG quality control, and `4` due to insufficient learning in the EDM task), leaving the exact `81` participants (`40` male, `39` female, `2` other; ages `18–31` years) distributed in `osf.io/aqrns`.
- **Upstream material not shared by the authors:** EEG recordings from the interleaved extrinsic (`EDM`) and intrinsic (`IDM`) decision-making task periods and post-ASR/AMICA cleaned files were not released upstream in `osf.io/aqrns`. Behavioral choice tables in the parent project (`osf.io/szy4t`) remain linked via `ReferencesAndLinks`.

## Acquisition and upstream preprocessing

1. **Original EEG acquisition (`1,000 Hz`):** Recorded from `63` active Ag/AgCl scalp electrodes (`actiCAP`, Brain Products GmbH; extended international `10–20` montage, online reference at the tip of the nose, ground at `AFz`, impedance `< 20 kΩ`) plus `1` vertical EOG channel (`64` channels total, stored in the EEGLAB `.set` headers), amplified by a **BrainAmp DC** system (`250 Hz` hardware low-pass filter) and digitized at **`1,000 Hz`**.
2. **Upstream processing prior to release (`EEGLAB 2024.0`, MATLAB R2022b):** Using `extract_rest_and_convert_to_BIDS.m`, signals were downsampled from **`1,000 Hz` to `250.0 Hz`**, FIR bandpass-filtered at **`1–45 Hz`** (`pop_eegfiltnew`), and the three `300-s` eyes-closed resting-state blocks (`EC1` before EDM, `EC2` between EDM and IDM, `EC3` after IDM) were extracted and concatenated in recording order into a single `sub-XX_task-rest_eeg.set` file per participant (`units: uV`). No bad-channel removal, ASR, average re-referencing, or ICA rejection was applied to these shared pre-ASR/ICA files so users can reproduce AMICA training across the concatenated segments.
3. **NEMAR BIDS curation:** Preserves the exact `250.0 Hz` EEGLAB `.set` signals, channel locations, and `EEG.event` markers from `osf.io/aqrns` without modifying sample values, adds `Manufacturer`/`EEGReference`/`EEGGround` metadata in `*_eeg.json`, and includes `derivatives/neuralreport/`.

## Task and event markers

- `task-rest`: concatenated eyes-closed resting-state EEG (`EC1` -> `EC2` -> `EC3`, `~905 s` per participant).
- Event markers stored in `EEG.event` inside each EEGLAB `.set` file:
  - `S111`: onset of `EC1` (`300 s` eyes-closed resting-state before `EDM`).
  - `S131`: onset of `EC2` (`300 s` eyes-closed resting-state between `EDM` and `IDM`).
  - `S151`: onset of `EC3` (`300 s` eyes-closed resting-state after `IDM`).
  - `boundary`: EEGLAB segment-splice boundary marker.

## Licence and ethics

- **Licence recorded for this deposit:** `CC-BY-4.0` (matching OSF child component `https://doi.org/10.17605/osf.io/aqrns`). The full licence text is in the `LICENSE` file at the dataset root.
- **Ethics approvals recorded in `dataset_description.json`:** `"The experimental protocol was approved by the Ethics Committee of the Graduate School of Education at Hiroshima University. All participants provided written informed consent prior to study participation, in line with the guidelines set by the Hiroshima University Research Ethics Committee and in accordance with the Declaration of Helsinki."` (verbatim from Section 2.1 of `https://doi.org/10.31234/osf.io/34jhy_v4`).

## File Layout

- `LICENSE`: Official NEMAR `CC-BY-4.0` license text, matching the `License` field in `dataset_description.json`.
- `dataset_description.json`: BIDS dataset metadata, authorship, `CC-BY-4.0` license, ethics approval, and `SourceDatasets` provenance.
- `participants.json`: Column description for `participants.tsv`.
- `participants.tsv`: Participant table listing all 81 subjects (`sub-01` through `sub-81`).
- `.bidsignore`, `.gitignore`, `.gitattributes`, `.nemar/`, `.github/`: Repository and BIDS-validator configuration files (not part of the data).
- `sub-<label>/eeg/`: Preprocessed eyes-closed resting-state EEG recordings in EEGLAB format (`sub-<label>_task-rest_eeg.set`, `.fdt`) and accompanying `*_eeg.json` sidecars (81 recordings total across 81 subjects, 250 Hz, 64 channels).
- `code/`: Upstream MATLAB analysis scripts (with local machine paths replaced by `<toolbox_dir>`).
- `derivatives/neuralreport/`: Automated signal QC reports generated with `neural_report_qc`.
- `sourcedata/`: Source provenance notes (`sourcedata/README`).
- `CHANGES`: Revision history.
