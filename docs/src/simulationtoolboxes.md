# EEG simulation toolboxes

This is a (likely incomplete) list of toolboxes for simulating EEG data (some also MEG): dedicated EEG simulation toolboxes, biophysical/brain-level simulators with EEG(/MEG) forward output, generative/ML EEG generators, and frameworks with embedded EEG simulation (e.g. closed-loop BCI). Sorted by the date of the last change on GitHub (checked in Jan'27).

!!! important
    This list is biased simply because the Unfold-Team created it. Please provide PRs if your package does not appear, has been updated or if the the labels are not representative to the toolbox. This page was automatically scraped by an LLM, contents are screened by humans.

*Updated* is the month (YYYY-MM) of the last commit to the toolbox's default branch on GitHub, taken from the GitHub API at check time — deliberately not the latest release, which can lag years behind actual development. Cells that could not be verified are marked "—" with the reason given in the cell. Toolboxes without a commit for 3+ years (or with unreachable repository/docs) are listed as *Inactive*.

## Active

| Toolbox | Simulates | Forward/source model | Noise & SNR control | Design & overlap support | Maintainer | Published | Updated | Language |
| ----------- | ----------- | --------- | ----------- | ----------- | ----------- | ----------- | ----------- | ----------- |
| [MNE-Python (`mne.simulation`)](https://mne.tools/stable/auto_examples/simulation/source_simulator.html) | Evoked and raw data from source time courses: ERPs, oscillations, single-trial | BEM/sphere forward models (reused by the simulation module) | Noise covariance, SNR parameter | Event-based stimuli, overlap manual | Gramfort | 2013 | 2026-12 | python |
| [TheVirtualBrain](https://github.com/the-virtual-brain/tvb-root) | Whole-brain network dynamics (e.g. seizures, resting state) with EEG/MEG output | Cortical-surface lead-field projection (EEG/MEG) | Noise in the neural-mass dynamics | — | Jirsa | 2013 | 2026-12 | python |
| [FieldTrip](https://github.com/fieldtrip/fieldtrip) | Dipole-based evoked/oscillatory sources (`ft_dipolesimulation`), network time series (`ft_connectivitysimulation`) | BEM/FEM lead fields via `ft_prepare_leadfield` | Noise added to the simulated sensor data | Trial definitions | Oostenveld | 2011 | 2026-12 | matlab |
| [UnfoldSim.jl](https://github.com/unfoldtoolbox/UnfoldSim.jl) | Single-trial ERPs, formula-based designs, onset distributions, event overlap (S-C-R), multi-subject, power analysis | Simple linear leadfield projection (multichannel) | Several noise types (incl. colored/pink), SNR control | Core feature: designs + overlapping event sequences | Schepers | 2025 | 2026-12 | julia |
| [HNN-Core](https://github.com/jonescompneurolab/hnn-core) | ERPs and alpha/beta/gamma rhythms from biophysically detailed thalamocortical circuits | NEURON-based cortical column, current-dipole output (MEG/EEG source scale) | — (no sensor-level noise model) | — | Jones | 2023 | 2026-12 | python |
| [Brainstorm](https://neuroimage.usc.edu/brainstorm/Tutorials/Simulations) | ERPs/oscillatory sources projected to scalp; SimMEEG plugin adds PLV/PLI/PAC | OpenMEEG BEM/FEM head models | Noise covariance, SNR | Trial protocols, multi-trial SimMEEG module | Tadel | 2011 | 2026-12 | matlab |
| [eeg-simulator](https://github.com/eegdb/eeg-simulator) | Real-time scalp EEG from cortical patches (dipoles or atlas labels) with configurable waveforms, coupling and live display | MNE-Python source spaces + BEM forward models | Stackable white, pink, 1/f, brown, line, EOG, EMG, ECG noise instances | — | eegdb | 2026 | 2026-11 | python |
| [LFPy](https://github.com/LFPy/LFPy) | Biophysical single-neuron and population activity: LFP, current dipole, EEG/MEG | NEURON multicompartment models + LFPykit forward (4-sphere EEG, MEG) | — (noise added by the user) | — | Hagen | 2014 | 2026-11 | python |
| [meegsim](https://github.com/ctrltz/meegsim) | Source-space template waveforms (oscillations, peaks, PSC) with SNR and connectivity control | Reuses MNE-Python forward models | Core feature (SNR control) | — | Jamshidi Idaji | 2024 | 2026-08 | python |
| [EMEG-FIPS](https://github.com/fardinafdideh/EMEG-FIPS) | Dipole-defined EEG/MEG signals for forward- and inverse-problem evaluation | FieldTrip lead fields | — (not documented) | — | Afdideh | 2023 | 2026-04 | matlab (FieldTrip) |
| [MultiSim](https://github.com/AlexLepauvre/multisim-neuro) | Multivariate EEG/MEG epochs with user-defined time-resolved experimental effects, multi-subject; MNE/EEGLAB export | — (sensor-level, spatial covariance) | Core feature: SNR control, noise level, spatial covariance, temporal smoothing, between-subject variability | Between-trial designs with condition effects in time windows | Lepauvre | 2025 | 2025-10 | python |
| [EEG-GAN](https://github.com/AutoResearch/EEG-GAN) | Generative: trial-level synthetic EEG learned from recorded data (augmentation) | — (data-driven, no forward model) | — (realism learned implicitly) | — | Musslick | 2025 | 2025-06 | python |
| [EEGg](https://github.com/Avayekta/EEG) | Synthetic EEG with ground-truth networks, selectable source locations/orientations | Source-to-scalp projection of dipolar sources (details in paper) | White Gaussian noise with user-set SNR | — | Vaziri | 2023 | 2024-08 | matlab |
| [SimMEEG](https://github.com/branelab/SimMEEG) | Event-related M/EEG with functional connectivity (PLV/PLI) and phase-amplitude coupling | FieldTrip-compatible lead fields | Noise configurations | Multiple trials with event-related changes | Herdman | 2021 | 2024-05 | matlab |
| [esinet](https://github.com/LukeTheHecker/esinet) | M/EEG from random extended source configurations (training/benchmarking ANN inverse solutions) | MNE-Python forward solutions | Target SNR, colored-noise exponent | — | Hecker | 2021 | 2024-04 | python |

# Inactive
The following toolboxes did not receive updates in the last years and we label them as inactive

| Toolbox | Simulates | Forward/source model | Noise & SNR control | Design & overlap support | Maintainer | Published | Updated | Language |
| ----------- | ----------- | --------- | ----------- | ----------- | ----------- | ----------- | ----------- | ----------- |
| [SEREEGA](https://github.com/lrkrol/SEREEGA) | ERPs, ERSPs, autoregressive/noise components, connectivity benchmarks | New York Head, HArtMuT, pediatric atlases, FieldTrip lead fields | SNR specification, random-source noise | Epochs with events, arbitrary activations summed into epochs (overlap) | Krol | 2018 | 2023-07 | matlab |
| [bci-simulator](https://github.com/mcvain/bci-simulator) | Closed-loop motor-imagery EEG with online decoding | Forward-solution-based scalp projection | Neural noise parameter | Closed-loop task trials | Shin | 2022 | 2023-03 | python |
| [SEED-G](https://github.com/aanzolin/SEED-G-toolbox) | Pseudo-EEG with imposed MVAR connectivity ground truth, inter-trial variability | New York Head | MVAR innovation noise | Trials, time-varying connectivity | Anzolin | 2021 | 2021-09 | matlab |
| [EEGSourceSim](https://github.com/svndl/EEGSourceSim) | Realistic scalp EEG from cortical ROIs for source estimation, connectivity, spatial filtering | Individual MRI-based BEM forward models (MNE) | Noise models fit to resting-state EEG, user-set SNR | Trials/events with ROI signals | Barzegaran | 2019 | 2019-09 | matlab |
| [simBCI](https://doi.org/10.1109/TNSRE.2018.2873061) | BCI-paradigm EEG (source-to-scalp with artifacts) for classifier/DSP testing | Volume-conduction forward model | Artifact and noise models | BCI paradigms (classes, trials) | Lindgren | 2018 | — (paper only, no public code repository) | matlab |
