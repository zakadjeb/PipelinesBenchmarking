# PipelinesBenchmarking

**A simulation-based benchmark for EEG preprocessing, independent component recovery, and neural signal reconstruction.**

## Toolboxes and Dependencies

- MATLAB
- EEGLAB
- SEREEGA
- HARTMUT
- Zapline-Plus
- DIPFIT
- GEDAI
- ASR
- AMICA

## Overview

EEG preprocessing involves numerous methodological decisions that influence the quality and interpretability of the resulting neural signals. However, evaluating the effectiveness of different preprocessing pipelines remains challenging because the underlying neural activity is generally unknown in empirical EEG recordings.

PipelinesBenchmarking addresses this challenge by generating synthetic EEG datasets with known ground-truth neural sources and systematically introducing different types and levels of noise. This provides a controlled framework for evaluating how different preprocessing strategies affect the recovery of neural sources, event-related potentials (ERPs), and power spectral densities (PSDs).

The project pays particular attention to mobile EEG and Mobile Brain/Body Imaging (MoBI), where movement-related artifacts and low signal-to-noise ratios present substantial methodological challenges.

The project is organized into three phases: **simulation, preprocessing, and evaluation.**

## Phase One — Simulating EEG

`PhaseOneSimulatingEEG.m`

The first phase generates synthetic EEG recordings using SEREEGA and HARTMUT, providing a physiologically informed simulation framework in which the underlying neural sources and their projections onto the scalp are known.

The simulation includes:

- 20 simulated participants.
- 20 minutes of continuous EEG per participant.
- Multiple neural sources with predefined spatial and temporal properties.
- Event-related activity, including central N100 and occipital P100 responses.
- Neural oscillatory activity.
- Eye blinks and horizontal eye movements.
- Neck muscle artifacts.
- Electrical line noise.

For each participant, three datasets are generated with different noise levels:

| Condition | Description | Compares to |
|---|---|---|
| Groundt truth | Clean simulated EEG data | - |
| Low noise | Relatively clean EEG recordings | Seated EEG experiments |
| Medium noise | Recordings with more pronounced artifacts | Motion-involving EEG |
| High noise | Challenging recordings representative of mobile EEG conditions | Fully mobile EEG |

The underlying neural activity serves as the ground truth against which the processed datasets are subsequently evaluated.

## Phase Two — Processing EEG

`PhaseTwoProcessingEEG.m`

The second phase implements a modular preprocessing framework that enables systematic comparisons between different EEG preprocessing pipelines. This is designed in a modular sense so that pipelines can easily be tested.

The loadModules currently include:

0. Load dataset
1. Zapline-Plus
2. Band-pass filtering
3. Downsampling
4. Channel localization
5. Bad channel detection and interpolation
6. GEDAI
7. Artifact Subspace Reconstruction (ASR)
8. Adaptive Mixture Independent Component Analysis (AMICA)
9. ICA weight transfer
10. Epoching
11. Autoreject epochs
12. Save dataset

All processed datasets are prepared and saved for evaluation in Phase Three.

## Phase Three — Comparing EEG

`PhaseThreeComparingEEG.m`

The third phase evaluates how successfully the different preprocessing pipelines recover the known ground truth. The evaluation is divided into three complementary studies, each addressing a distinct methodological question.

### Study 1 — Independent Component Recovery

**How accurately do different preprocessing pipelines recover the underlying neural sources?**

The first study investigates the ability of AMICA to recover the simulated independent components under different preprocessing and noise conditions.

Since the original mixing matrix is known, the estimated mixing matrices can be directly compared against the ground truth after accounting for the permutation, polarity, and scaling ambiguities inherent to ICA.

The evaluation focuses on:
- Matching estimated independent components to ground-truth sources.
- Spatial similarity between estimated and ground-truth component projections.
- Accuracy of mixing matrix recovery.
- Robustness of source recovery across noise levels.

The objective is to determine which preprocessing strategies best facilitate the recovery of the original neural sources.

### Study 2 — Neural Signal Recovery Without AMICA

**How well can preprocessing pipelines recover neural signals without independent component decomposition?**

The second study evaluates preprocessing strategies that do not rely on AMICA. Processed EEG signals are compared directly against the ground-truth EEG at the channel level, focusing on two fundamental measures:

- **Event-related potentials (ERPs):** Recovery of the amplitude, latency, and morphology of simulated event-related responses.
- **Power spectral densities (PSDs):** Recovery of the spectral properties of the underlying neural activity.

### Study 3 — Neural Signal Recovery With AMICA and Weight Transfer

**Can the datasets used for estimating ICA weights and reconstructing neural activity be optimized independently?**

The third study investigates whether transferring ICA weights between differently preprocessed datasets improves the recovery of neural activity.

Four strategies are compared:

| Strategy | ICA weight estimation | Weight application |
|---|---|---|
| AMICA | Without GEDAI | Without GEDAI |
| GEDAI + AMICA | With GEDAI | With GEDAI |
| AMICA → GEDAI + AMICA | Without GEDAI | With GEDAI |
| GEDAI + AMICA → AMICA | With GEDAI | Without GEDAI |

The motivation is that the preprocessing conditions that facilitate independent component decomposition may not necessarily be the same conditions that best preserve the original neural signals. For example, GEDAI may improve the estimation of independent components, while applying the resulting ICA weights to data that have not undergone GEDAI may result in a different balance between artifact and neural signal quality.

As in Study 2, the evaluation focuses on the recovery of ERPs and PSDs relative to the ground truth.

## What Are We Actually Benchmarking?

PipelinesBenchmarking is not designed to identify a single universally optimal EEG preprocessing pipeline. Instead, it provides a controlled framework for investigating multiple, potentially competing, objectives of EEG preprocessing. Some strategies may be better for mobile rather than seated experiments.

A pipeline that performs exceptionally well in recovering independent components may not necessarily perform equally well in preserving ERPs or PSDs. Likewise, a pipeline that performs well under low-noise conditions may not generalize to mobile EEG recordings.

**The overarching objective is therefore not simply to determine which pipeline performs best, but to understand which preprocessing strategies perform best, for which analytical objectives, and under which recording conditions.**

## Project Status

This project is under active development. Simulation parameters, preprocessing configurations, and evaluation metrics may evolve as the benchmarking framework is refined.

## Researchers

- Amir Kalantarifard — Aalborg University
- Sevgi Şengül Ayan — Antalya Bilim University
- Zakaria Djebbara, Aalborg University


Brain, Behavior, Architecture Research (BBAR)  
Department of Architecture, Design and Media Technology  
Aalborg University, Denmark