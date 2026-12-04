%% Zhu_02_Ch_LRTCcalc_BIDS.m
%
% Shareable version of the channel-wise alpha-band LRTC (DFAe)
% calculation script.
%
% This script is intended to be run on the output of
% ZhuTask_continuous_01_preprocessUsingCL_ASR_forRest_BIDS.m, i.e. on
% the fully cleaned, per-condition files saved under:
%   derivRoot/sub-XX/eeg/sub-XX_task-ECn_desc-cleaned_eeg.set
%
% Background on LRTC / DFA:
%   https://www.frontiersin.org/articles/10.3389/fphys.2012.00450/full
%
% Requirements: EEGLAB, and the NBT toolbox
%   (https://github.com/NBT-Analytics/NBTpublic)

clear;

%% ======================= SETTINGS (EDIT THESE) =========================

% Path to your local EEGLAB installation. EDIT to match your own
% environment.
eeglabPath = 'D:\MATLAB\eeglab2025.0.0';

% Path to your local NBT toolbox installation. EDIT to match your own
% environment.
NBT_Path = 'D:\MATLAB\NBTpublic-NBTv0.5.5-public';

% Path to the "preprocessed" derivatives folder produced by
% ZhuTask_continuous_01_preprocessUsingCL_ASR_forRest_BIDS.m (the
% folder that directly contains the sub-01, sub-02, ... folders).
derivRoot = fullfile(pwd, 'derivatives', 'preprocessed');

% Where the LRTC/DFA results will be written. Following the BIDS
% "derivatives" convention, this is a sibling folder under derivatives.
dataSaveFolder = fullfile(fileparts(derivRoot), 'lrtc_dfa_results');

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Everything below this line matches the original in-house analysis
% script and its parameters, unchanged.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

lowcut  = 1;  % Hz low cut filter setting (for filename labeling only)
highcut = 45; % Hz high cut filter setting (for filename labeling only)

% must match the preprocessing settings
condName = {'EC1', 'EC2', 'EC3'};
RestDuration  = 5; % (in minutes)
epochDuration = 5 * 60; % (in seconds)

%% settings for DFA

deltaRange = [1 4];   % Hz
thetaRange = [4 8];
alphaRange = [8 13];
betaRange  = [13 30];
gammaRange = [30 45];
Ranges = {[8 13]}; 

FitInt_broad = [2 16]; % in seconds; 16s follows Meisel et al. 2017, Sci. Rep.
FitInt_delta = [2 16];
FitInt_theta = [2 16];
FitInt_alpha = [2 16];
FitInt_beta  = [2 16];
FitInt_gamma = [2 16];
FitIntervals = {FitInt_alpha}; % order must match Ranges

CalcInterval = [0.1 30]; % in seconds

%% ======================= END OF SETTINGS ===============================

% install NBT
restoredefaultpath;
addpath(eeglabPath);
addpath(genpath(NBT_Path));
if ~exist(dataSaveFolder, 'dir')
    mkdir(dataSaveFolder);
end
if ~exist(fullfile(dataSaveFolder, 'Ch_DFAe'), 'dir')
    mkdir(fullfile(dataSaveFolder, 'Ch_DFAe'));
end

%% Auto-detect participants from the derivatives folder (sub-* folders)
d = dir(fullfile(derivRoot, 'sub-*'));
d = d([d.isdir]);
subjs = {d.name};
fprintf('Found %d participants in %s\n', length(subjs), derivRoot);

%% Main loop
for s = 1:length(subjs)
    %% LRTC
    disp(subjs{s});
    eeglab;

    for c = 1:length(condName)

        srcFolder = fullfile(derivRoot, subjs{s}, 'eeg');
        srcFile   = sprintf('%s_task-%s_desc-cleaned_eeg.set', subjs{s}, condName{c});
        EEG = pop_loadset('filename', srcFile, 'filepath', srcFolder);

        %NBT;
        SignalInfo = nbt_Info; %this initializes an Info Object
        SignalInfo.converted_sample_frequency = EEG.srate;
        SignalInfo.subjectID = subjs{s};
        SignalInfo.condition = condName{c};

        Signal = EEG.data';

        for frq = 1:length(Ranges)
            % Filter the signal and extract the amplitude envelope:
            AmplitudeEnvelope = nbt_GetAmplitudeEnvelope(Signal, SignalInfo, Ranges{1, frq}(1, 1), Ranges{1, frq}(1, 2), 2 / Ranges{1, frq}(1, 1));

            for ch = 1:size(Signal, 2)
                [DFAobject, ch_DFA_exp(frq, ch)] = nbt_doDFA(AmplitudeEnvelope(:, ch), SignalInfo, FitIntervals{frq}, CalcInterval, 0.75, 0, 1, 20); %#ok<SAGROW>
                ch_DFA_y(frq, ch, :) = DFAobject.DFA_y{1, 1}; %#ok<SAGROW>
            end
        end
        EEG.ch_DFA_exp = ch_DFA_exp;
        EEG.ch_DFA_y = ch_DFA_y;

        %% save
        destFolder = fullfile(derivRoot, subjs{s}, 'eeg');
        destName = sprintf('%s_task-%s_desc-DFAe2-16calc01-30_eeg.set', subjs{s}, condName{c});
        EEG = eeg_checkset(EEG);
        EEG = pop_saveset(EEG, 'filename', destName, 'filepath', destFolder);
        EEG = eeg_checkset(EEG);
        clear DFAobject

        allDFAe(s, c, :, :) = EEG.ch_DFA_exp; %#ok<SAGROW>
        allDFA_y(s, c, :, :, :) = ch_DFA_y; %#ok<SAGROW>
    end
end

%% Summary outputs
% NOTE: because 'subjs' now contains de-identified BIDS labels
% (sub-01, sub-02, ...) rather than the original date/initial-coded
% folder names, the summary filenames below are safe to share as-is.

allDFAe2dim = reshape(permute(allDFAe, [1, 4, 3, 2]), [length(subjs), length(condName) * length(Ranges) * size(Signal, 2)]);
csvwrite(fullfile(dataSaveFolder, sprintf('SummaryChDFAe_2-16_calc01-30_%s_%s.csv', subjs{1}, subjs{length(subjs)})), allDFAe2dim);

chAveDFAe = mean(allDFAe, 4);
chAveDFAe2dim = reshape(permute(chAveDFAe, [1, 3, 2]), [length(subjs), length(condName) * length(Ranges)]);
csvwrite(fullfile(dataSaveFolder, sprintf('SummaryChAveDFAe_2-16_calc01-30_%s_%s.csv', subjs{1}, subjs{length(subjs)})), chAveDFAe2dim);

allDFAy_chave = squeeze(mean(allDFA_y, 4));
EC1_allDFAy_chave = squeeze(log10(allDFAy_chave(:, 1, :)));
EC2_allDFAy_chave = squeeze(log10(allDFAy_chave(:, 2, :)));
EC3_allDFAy_chave = squeeze(log10(allDFAy_chave(:, 3, :)));

save(fullfile(dataSaveFolder, 'Ch_DFAe', sprintf('ChDFAe_results_2-16s_DFAe_y_%s_%s.mat', subjs{1}, subjs{length(subjs)})), ...
    'allDFAe', 'allDFA_y', 'allDFAy_chave', 'EC1_allDFAy_chave', 'EC2_allDFAy_chave', 'EC3_allDFAy_chave', '-v7.3');

disp('done');
