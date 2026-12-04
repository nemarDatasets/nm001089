%% Zhu_03_Ch_power_PLE_FOOOF_BIDS.m
%
% Shareable version of the channel-wise FOOOF (aperiodic exponent,
% offset, band power, peak parameters) calculation script.
%
% This script is intended to be run on the output of
% ZhuTask_continuous_01_preprocessUsingCL_ASR_forRest_BIDS.m, i.e. on
% the fully cleaned, per-condition files saved under:
%   derivRoot/sub-XX/eeg/sub-XX_task-ECn_desc-cleaned_eeg.set
%
% ALL ANALYSIS STEPS AND PARAMETERS ARE IDENTICAL TO THE ORIGINAL
% SCRIPT (spectopo settings, FOOOF settings/frequency range, band
% definitions, peak-detection ranges, etc.).

%% 初期化
clear;
close all;

% =========================================================================
% 【設定エリア】ご自身の環境・データ配置に合わせて書き換えてください
% =========================================================================

% 1. FOOOF (fooof_mat) のパス
fooofPath = 'D:\MATLAB\fooof_mat-main';

% 2. EEGLAB のパス
eeglabPath = 'D:\MATLAB\eeglab2025.0.0';

% 3. NBT Toolbox のパス (除外用)
NBT_Path = 'D:\MATLAB\NBTpublic-NBTv0.5.5-public';

% 4. BIDS derivatives (preprocessed) フォルダのパス
%    ZhuTask_continuous_01_preprocessUsingCL_ASR_forRest_BIDS.m の出力先
derivRoot = fullfile(pwd, 'derivatives', 'preprocessed');
% 5. 結果の保存先 (BIDS derivativesの規約に沿ったフォルダ)
dataSaveFolder = fullfile(fileparts(derivRoot), 'power_fooof_results');

% =========================================================================

% パスの追加と除外
restoredefaultpath;
addpath(eeglabPath);
addpath(genpath(fooofPath)); % FOOOFのパスを追加
rmpath(genpath(NBT_Path));   % NBTのパスを除外

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% 以下は元の解析スクリプトと同一のパラメータ設定です(変更していません)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% パラメータ設定
lowcut = 1;  % Hz low cut filter setting (ファイル名ラベル用のみ)
highcut = 45; % Hz high cut filter setting (ファイル名ラベル用のみ)
condName = {'EC1', 'EC2', 'EC3'};
frange = [1.5, 45];
chNum = 63; % 電極数

% 保存フォルダ作成
if ~exist(dataSaveFolder, 'dir')
    mkdir(dataSaveFolder);
end
figSaveFolder = fullfile(dataSaveFolder, 'Group_Average_Figures');
if ~exist(figSaveFolder, 'dir')
    mkdir(figSaveFolder);
end
perChannelFolder = fullfile(dataSaveFolder, 'PerChannel_CSV');
if ~exist(perChannelFolder, 'dir')
    mkdir(perChannelFolder);
end

%% 参加者の自動検出(BIDS derivativesフォルダのsub-*から)
d = dir(fullfile(derivRoot, 'sub-*'));
d = d([d.isdir]);
subjs = {d.name};
fprintf('Found %d participants in %s\n', length(subjs), derivRoot);

%% データ格納用変数の事前割り当て
numSubj = length(subjs);
numCond = length(condName);

% 集約用行列
All_Spectra = [];
All_ApFit   = [];

% 指標格納用 (Subject x Condition x Channel)
Metric_Offset    = nan(numSubj, numCond, chNum);
Metric_Exponent  = nan(numSubj, numCond, chNum);
Metric_R2        = nan(numSubj, numCond, chNum);
Metric_Error     = nan(numSubj, numCond, chNum);

% バンドパワー格納用 (Delta, Theta, Alpha, Beta, Gamma) -> 5 bands
Metric_BandPower = nan(numSubj, numCond, chNum, 5);
Metric_BandPower_NoAp = nan(numSubj, numCond, chNum, 5);

% ピーク情報格納用 (Broad, Theta, Alpha, Beta) -> 4 bands
Metric_Peak_Freq = nan(numSubj, numCond, chNum, 4);
Metric_Peak_Power = nan(numSubj, numCond, chNum, 4);
Metric_Peak_BW   = nan(numSubj, numCond, chNum, 4);

% EEGLAB起動
[ALLEEG, EEG, CURRENTSET, ALLCOM] = eeglab;

% FOOOF設定用構造体
settings = struct();

%% メインループ
for s = 1:length(subjs)
    disp(['Processing: ' char(subjs{s})]);

    for cond = 1:length(condName)

        % ファイルのロード(BIDS derivatives命名規則)
        fileName = sprintf('%s_task-%s_desc-cleaned_eeg.set', subjs{s}, condName{cond});
        filePath = fullfile(derivRoot, subjs{s}, 'eeg');

        try
            EEG = pop_loadset('filename', fileName, 'filepath', filePath);
            [ALLEEG, EEG, CURRENTSET] = eeg_store(ALLEEG, EEG, 0);
        catch
            warning(['File not found: ' fileName]);
            continue; % ファイルがない場合はスキップ
        end

        % パワースペクトル算出 (Spectopo)
        [spectra, freqs] = spectopo(EEG.data, 0, EEG.srate, 'freqfac', 2, 'plot', 'off', 'freqrange', frange);

        % 周波数インデックスと変数の初期化（初回のみ）
        if s == 1 && cond == 1
            rangeIdx = find(freqs >= frange(1) & freqs <= frange(2));
            freqs_vec = freqs(rangeIdx);
            if size(freqs_vec, 1) > 1
                freqs_vec = freqs_vec';
            end
            freqs_target = freqs_vec;

            All_Spectra = nan(numSubj, numCond, chNum, length(freqs_target));
            All_ApFit   = nan(numSubj, numCond, chNum, length(freqs_target));
        end

        % スペクトルデータの前処理
        psds = spectra';
        psds = psds(rangeIdx, :);
        psds = 10.^(psds / 10);

        % FOOOF解析 (各チャンネル)
        for ch = 1:EEG.nbchan
            try
                fooof_res = fooof(freqs_target, psds(:, ch)', frange, settings, 1);

                % --- 基本指標の取得 ---
                Metric_Offset(s, cond, ch)   = fooof_res.aperiodic_params(1);
                Metric_Exponent(s, cond, ch) = fooof_res.aperiodic_params(2);

                Metric_R2(s, cond, ch)    = fooof_res.r_squared;
                Metric_Error(s, cond, ch) = fooof_res.error;

                All_Spectra(s, cond, ch, :) = fooof_res.power_spectrum;
                All_ApFit(s, cond, ch, :)   = fooof_res.ap_fit;

                % --- ピーク解析とバンドパワー ---
                peak_params = fooof_res.peak_params;
                if isempty(peak_params)
                    peak_params = [NaN, NaN, NaN];
                end

                power_spectrum_apfit = fooof_res.power_spectrum - fooof_res.ap_fit;

                ranges = {[1.5 4], [4 8], [8 13], [13 30], [30 45]};
                for b = 1:5
                    f_idx = find(freqs_target >= ranges{b}(1) & freqs_target < ranges{b}(2));
                    if ~isempty(f_idx)
                        Metric_BandPower(s, cond, ch, b) = mean(fooof_res.power_spectrum(f_idx));
                        Metric_BandPower_NoAp(s, cond, ch, b) = mean(power_spectrum_apfit(f_idx));
                    end
                end

                peak_ranges = {[1.5 45], [4 8], [8 13], [13 30]};
                for p = 1:4
                    p_range = peak_ranges{p};
                    in_band_indices = find(peak_params(:, 1) >= p_range(1) & peak_params(:, 1) < p_range(2));

                    if ~isempty(in_band_indices)
                        [~, max_i] = max(peak_params(in_band_indices, 2));
                        target_idx = in_band_indices(max_i);

                        Metric_Peak_Freq(s, cond, ch, p)  = peak_params(target_idx, 1);
                        Metric_Peak_Power(s, cond, ch, p) = peak_params(target_idx, 2);
                        Metric_Peak_BW(s, cond, ch, p)    = peak_params(target_idx, 3);
                    end
                end

            catch ME
                warning(['FOOOF failed at Subj ' num2str(s) ', Cond ' num2str(cond) ', Ch ' num2str(ch) ': ' ME.message]);
            end
        end

        EEG = []; ALLEEG = [];
    end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% 以下、CSV出力部分。集計方法自体(平均の取り方等)は変更していませんが、
% LRTC/DFAスクリプトと同様に、チャンネル平均に加えて、チャンネルごとの
% 値も出力するようにしています。
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% チャンネルごとのCSV出力 (Subject x [Condition x Channel] 形式)
% subjsは既にBIDSの匿名化ラベル(sub-01, sub-02, ...)になっているため、
% このままファイル名に使って共有して問題ありません。

metricsToExport = {'Metric_Offset', 'Metric_Exponent', 'Metric_R2', 'Metric_Error'};
for m = 1:length(metricsToExport)
    metricName = metricsToExport{m};
    metricData = eval(metricName); % Subject x Condition x Channel
    reshaped = reshape(permute(metricData, [1, 3, 2]), [numSubj, chNum * numCond]);
    csvwrite(fullfile(perChannelFolder, sprintf('PerChannel_%s_%s_%s.csv', metricName, subjs{1}, subjs{end})), reshaped);
end

bandNames = {'Delta', 'Theta', 'Alpha', 'Beta', 'Gamma'};
peakBandNames = {'Broad', 'Theta', 'Alpha', 'Beta'};

% バンドパワー (Subject x [Condition x Channel] を band ごとに出力)
for b = 1:5
    reshapedBP = reshape(permute(squeeze(Metric_BandPower(:, :, :, b)), [1, 3, 2]), [numSubj, chNum * numCond]);
    csvwrite(fullfile(perChannelFolder, sprintf('PerChannel_BandPower_%s_%s_%s.csv', bandNames{b}, subjs{1}, subjs{end})), reshapedBP);

    reshapedBPNoAp = reshape(permute(squeeze(Metric_BandPower_NoAp(:, :, :, b)), [1, 3, 2]), [numSubj, chNum * numCond]);
    csvwrite(fullfile(perChannelFolder, sprintf('PerChannel_BandPowerNoAp_%s_%s_%s.csv', bandNames{b}, subjs{1}, subjs{end})), reshapedBPNoAp);
end

% ピーク情報 (Subject x [Condition x Channel] を peak band ごとに出力)
for p = 1:4
    reshapedPF = reshape(permute(squeeze(Metric_Peak_Freq(:, :, :, p)), [1, 3, 2]), [numSubj, chNum * numCond]);
    csvwrite(fullfile(perChannelFolder, sprintf('PerChannel_PeakFreq_%s_%s_%s.csv', peakBandNames{p}, subjs{1}, subjs{end})), reshapedPF);

    reshapedPP = reshape(permute(squeeze(Metric_Peak_Power(:, :, :, p)), [1, 3, 2]), [numSubj, chNum * numCond]);
    csvwrite(fullfile(perChannelFolder, sprintf('PerChannel_PeakPower_%s_%s_%s.csv', peakBandNames{p}, subjs{1}, subjs{end})), reshapedPP);

    reshapedPBW = reshape(permute(squeeze(Metric_Peak_BW(:, :, :, p)), [1, 3, 2]), [numSubj, chNum * numCond]);
    csvwrite(fullfile(perChannelFolder, sprintf('PerChannel_PeakBW_%s_%s_%s.csv', peakBandNames{p}, subjs{1}, subjs{end})), reshapedPBW);
end

disp(['Per-channel CSVs saved to: ' perChannelFolder]);

%% 集約データのCSV保存（チャンネル平均；元のスクリプトと同じ内容）
Avg_Offset   = squeeze(nanmean(Metric_Offset, 3));
Avg_Exponent = squeeze(nanmean(Metric_Exponent, 3));
Avg_R2       = squeeze(nanmean(Metric_R2, 3));
Avg_Error    = squeeze(nanmean(Metric_Error, 3));
Avg_BP       = squeeze(nanmean(Metric_BandPower, 3));
Avg_BP_NoAp  = squeeze(nanmean(Metric_BandPower_NoAp, 3));
Avg_Peak_Freq = squeeze(nanmean(Metric_Peak_Freq, 3));
Avg_Peak_Pow  = squeeze(nanmean(Metric_Peak_Power, 3));
Avg_Peak_BW   = squeeze(nanmean(Metric_Peak_BW, 3));

T = table(subjs', 'VariableNames', {'SubjectID'});

for c = 1:length(condName)
    cName = condName{c};

    T.([cName '_Offset'])   = Avg_Offset(:, c);
    T.([cName '_Exponent']) = Avg_Exponent(:, c);
    T.([cName '_R2'])       = Avg_R2(:, c);
    T.([cName '_Error'])    = Avg_Error(:, c);

    for b = 1:5
        T.([cName '_Power_' bandNames{b}]) = Avg_BP(:, c, b);
        T.([cName '_PowerNoAp_' bandNames{b}]) = Avg_BP_NoAp(:, c, b);
    end

    for p = 1:4
        T.([cName '_PeakFreq_' peakBandNames{p}]) = Avg_Peak_Freq(:, c, p);
        T.([cName '_PeakPow_' peakBandNames{p}])  = Avg_Peak_Pow(:, c, p);
        T.([cName '_PeakBW_' peakBandNames{p}])   = Avg_Peak_BW(:, c, p);
    end
end

csvName = fullfile(dataSaveFolder, 'Summary_Indices_ChAverage.csv');
writetable(T, csvName);
disp(['CSV saved to: ' csvName]);

%% 図の作成と保存(元のスクリプトと同じ内容)
Subj_Spectra = squeeze(nanmean(All_Spectra, 3));
Subj_ApFit   = squeeze(nanmean(All_ApFit, 3));
PlotData = struct();
PlotData.freqs = freqs_target;

for c = 1:length(condName)
    current_spectra = squeeze(Subj_Spectra(:, c, :));
    current_apfit   = squeeze(Subj_ApFit(:, c, :));

    mean_spectra = nanmean(current_spectra, 1);
    se_spectra   = nanstd(current_spectra, 0, 1) ./ sqrt(sum(~isnan(current_spectra(:, 1))));
    mean_apfit   = nanmean(current_apfit, 1);
    se_apfit     = nanstd(current_apfit, 0, 1) ./ sqrt(sum(~isnan(current_apfit(:, 1))));

    PlotData.(condName{c}).Mean_Spectra = mean_spectra;
    PlotData.(condName{c}).SE_Spectra   = se_spectra;
    PlotData.(condName{c}).Mean_ApFit   = mean_apfit;
    PlotData.(condName{c}).SE_ApFit     = se_apfit;

    h = figure('Visible', 'off');
    hold on;

    fill([freqs_target fliplr(freqs_target)], [mean_spectra + se_spectra fliplr(mean_spectra - se_spectra)], 'b', 'FaceAlpha', 0.2, 'EdgeColor', 'none');
    fill([freqs_target fliplr(freqs_target)], [mean_apfit + se_apfit fliplr(mean_apfit - se_apfit)], 'g', 'FaceAlpha', 0.2, 'EdgeColor', 'none');

    p1 = plot(freqs_target, mean_spectra, 'b', 'LineWidth', 2);
    p2 = plot(freqs_target, mean_apfit, 'g--', 'LineWidth', 2);

    set(gca, 'XScale', 'log');
    grid on;
    xlabel('Frequency (Hz)');
    ylabel('Power (log10)');
    title(['Group Average: ' condName{c}]);
    legend([p1 p2], {'Power Spectrum', 'Aperiodic Fit'});

    saveas(h, fullfile(figSaveFolder, ['GroupAve_' condName{c} '_Spectra.jpg']));
    close(h);
end

save(fullfile(dataSaveFolder, 'Spectra_Figure_Data.mat'), 'PlotData');
disp('All processes completed successfully.');
