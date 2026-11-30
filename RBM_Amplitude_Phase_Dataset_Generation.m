clc
close all
clear

%% 
saveFLAG = 1;
check_regions = 0;
checkTiles = 0   ;

% if saveFLAG == 1
    searchPath = 'C:\Users\Fatemeh.Mirhosseini\OneDrive - University of Luxembourg\VitalSignMonitor\data\004_SleepingDrivingSimulation\';
fileList = {
    '20241017T142640865281+0200_ldh'
   '20241011T144504877872+0200_mbg'
    '20241007T145356617559+0200_daa'
   '20241007T120519017910+0200_aga' 
   '20241014T142753824733+0200_wab'
    '20241009T101507877059+0200_dta'
    };

X_all = [];
Y_all = [];
%meta_all = struct('file',{},'tile',{},'label',{});

meta_all = struct( ...
    'time',{}, ...
    'phase',{}, ...
    'amp',{}, ...
    'label',{}, ...
    'file',{}, ...
    'chest',{}, ...        % ← ADD
    'chest_time',{}, ...   % ← ADD
    'fs_opti',{} ...       % ← ADD
);

% feature_names = { ...
%     'Var','RMS','PtP','ZCR','MOB','Entropy', ...
%     'Lag-1-autocorr','Autocorr-decay', ...
%     'Kurtosis','Spec-power_ratio','Skewness'};

feature_names = { ...
    'Var','RMS','PtP','Max','Var-Peak', ...
    'dx-RMS', ...
    'dx-Var','RBM-Coverage','Abs'};


    %% parameters

    param.rb_clip = [10 30];
    param.minBR_bpm = 12;
    param.maxBR_bpm = 30;
     

    % processing time window [s] 
    param.processingTimeWindow = 10;
    % update rate [s]
    param.updateRate = 1;

    % clutter filtering in time domain
    param.flagTimeDomainStaticFilter = 1;

    % phase demodulation: offset
    param.offsetCorrection = 0;%1
    % method: 'CSD', 'abs', 'AD', 'eDACM', 'LD'
    param.IQdemod = 'AD';
    param.flagDcRemoval = 0;

    % range bin snr maximization
    param.flagRbSnrMaxim = 0;
    param.adjacentRangeBins = 9;

    % correlation processing
    param.flagCorrProcessing = 1;
    param.corrThres = 0.9;

    % flag for high-pass filter
    param.flagHPFilter = 0;

    % flag for autocorrelation before FFT
    param.flagAutocorr = 1;

    % flag for detrend before FFT
    param.flagDetrend = 0;

    % NMF
    % stft window [s]
    param.stftWindow = 3;
    % stft overlap [s]
    param.stftOverlap = 2;
    % number of fonts
    param.nmf_k = 15;

    % NLS
    param.useNLS = 0;
    param.flagTrackPrev = 1;
    param.trackInterv = 5;

    % smooth output
    param.smooth_window = 5;

    % performance
    param.acc_interval = 3;
    param.snr_thres = 29;

    % add data debug
    debug1 = 0;
    % frame level debug
    debug2 = 0;
    % final per usr
    debug3 = 0;
    % final per usr, with PSG
    debug4 = 1;

    %% variables

    frame_rate = 50;

    param.nBrFFT = round(2*frame_rate*param.processingTimeWindow)-1;%4096;

    variable = [];
    variable.fs = frame_rate;
    variable.fc = 60e9;
    variable.c = physconst('LightSpeed');
    variable.lambda = variable.c/variable.fc;
    freqArray = (0:(param.nBrFFT-1))*frame_rate/param.nBrFFT*60;

    % overlap time window [s]
    variable.overlapTimeWindow = param.processingTimeWindow-param.updateRate;

    d_filter = designfilt('highpassiir', ...       % Response type
        'StopbandFrequency',(param.minBR_bpm-2)/60, ...     % Frequency constraints
        'PassbandFrequency',param.minBR_bpm/60, ...
        'StopbandAttenuation',40, ...    % Magnitude constraints
        'PassbandRipple',1, ...
        'SampleRate',frame_rate);               % Sample rate


    % freqz(d_filter.Coefficients,[],frame_rate)
    % keyboard

    %% reading radar data
targetLen = 256;

X_cell = {};
Y_all  = [];
sample_idx = 0;



for file_counter = 1:length(fileList)
    
    file_id = file_counter;
    filename = fileList{file_counter};   % Current filename
    if numel(filename)~=0
        subject = filename(end-2:end);
        usr_folders = dir([searchPath 'radar\*_' subject]);
    else
        usr_folders = dir([searchPath 'radar\*+0200_*']);
    end

    for iUsr = 1:numel(usr_folders)

        usr_name = usr_folders(iUsr).name;

        subject = filename(end-2:end);

        mat_files = dir([searchPath 'radar\' usr_name '\*.mat']);

        rangeFFT = [];
        radar_snr = [];
        radar_BR = [];
        rgBin_idx = [];

        for iFile=1:numel(mat_files)

            load([mat_files(iFile).folder '\' mat_files(iFile).name]);

            rangeFFT = [rangeFFT; double(Data.Radar.RangeFFT)];

            %keyboard

        end

        %% main - all data processing
        % for visualization and debugging

        if debug1

            % range gating
            rangeFFT(:,1:param.rb_clip(1)) = 0;
            rangeFFT(:,param.rb_clip(2):end) = 0;

            % removing sync event
            %rangeFFT = rangeFFT(500:end,:);

            % BR FFT
            brFFT = fft(abs(rangeFFT),[],1);

            % filtering
            brFFT = brFFT(1:round(end/2),:);
            brFFT(1:10,:) = 0;

            % find better (most periodic) range bin
            [~,idx] = max(abs(brFFT),[],"all");
            [~,col] = ind2sub(size(brFFT),idx);

            rgBin_idx = col;

            Amplitude = abs(rangeFFT(:,rgBin_idx));
            %displacement = displacement-mean(displacement);

            spec = fft(Amplitude,param.nBrFFT);
            spec = spec(1:end/4,:);
            spec(1:10,:) = 0;

            % figure(1)
            % subplot(2,2,1)
            % imagesc(abs(rangeFFT))
            % colormap jet
            % colorbar
            % title('Range FFT')
            % hold off
            % 
            % subplot(2,2,2)
            % imagesc(1:size(brFFT,2),freqArray,abs(brFFT))
            % hold on
            % xline(rgBin_idx,'r','LineWidth',4)
            % title('BR FFT')
            % xlabel('Rg bin')
            % ylabel('BR (bpm)')
            % colormap jet
            % colorbar
            % ylim([0 90])
            % 
            % subplot(2,2,3)
            % timeArray = (0:(numel(displacement)-1))*1/frame_rate;
            % plot(timeArray,displacement,'LineWidth',1)
            % title(['Disp. (abs), rb ' num2str(rgBin_idx)])
            % xlabel('Time (s)')
            % grid on
            % 
            % subplot(2,2,4)
            % plot(freqArray(1:numel(spec)),abs(spec),'LineWidth',1)
            % xlim([0 90])
            % title(['BR FFT, rb ' num2str(rgBin_idx)])
            % xlabel('BR (bpm)')
            % grid on

            keyboard

        end

%% Choosing the right range FFT and findng the Total I-Q signal
            rangeFFT(:,1:param.rb_clip(1)) = 0;
            rangeFFT(:,param.rb_clip(2):end) = 0;

            % removing sync event
            %rangeFFT = rangeFFT(500:end,:);

            % BR FFT
            brFFT = fft(abs(rangeFFT),[],1);

            % filtering
            brFFT = brFFT(1:round(end/2),:);
            brFFT(1:10,:) = 0;

            % find better (most periodic) range bin
            [~,idx] = max(abs(brFFT),[],"all");
            [~,col] = ind2sub(size(brFFT),idx);

            rgBin_idx = col;
            Amplitude = abs(rangeFFT(:,rgBin_idx));
            %displacement = displacement-mean(displacement);
            t_final = seconds(Data.Radar.Time(end));
            %t = linspace(0,t_final,t_final*50);
            t= linspace(0, length(Amplitude)/50, length(Amplitude));

            % t_end_video = 37.41*60;
            % [~, idx_t] = min(abs(t - t_end_video));
            % t = t(1:idx_t);

            unwraped_whole_phase = phaseDemodulation(rangeFFT(:,rgBin_idx),param,variable); % IQ signal compensation and unwrapping
            I = real(rangeFFT(:,rgBin_idx));
            Q = imag(rangeFFT(:,rgBin_idx));

            % corrected_signal = Circle_filter(I + 1j*Q);
            [phase_tiles, sig_tiles, time_tiles, phase_recon, sig_recon] = circle_phase_portions(I, Q, t, frame_rate);
            %return
            unwraped_whole_phase = unwrap(angle(sig_recon)); 
            I = real(sig_recon);
            Q = imag(sig_recon);
            % unraped_whole_phase = unwrap(angle(rangeFFT(:,rgBin_idx)));

%% Optitrack Signal Analysis
        %% reading psg

        psg_files = dir([searchPath 'PSG\matlab\PSG1Hz*' subject '*.mat']);

        load([psg_files.folder '\' psg_files.name]);

        timeline = dir([searchPath 'PSG\matlab\timeline*' subject '*.mat']);

        if numel(timeline)>0
            load([timeline.folder '\' timeline.name],'tabella_timeline');
            tabella_1Hz.Time.TimeZone = tabella_timeline.Time.TimeZone;
            tabella_1Hz.Time.Day = 1; tabella_1Hz.Time.Month = 1;
            tabella_timeline.Time.Day = 1; tabella_timeline.Time.Month = 1;
        end
%% Optitrack data

        
        optitrack_files = dir([searchPath 'Optitrack\sleeping_driving_protocol_*' subject '*.mat']);

        opti_signal = load([optitrack_files.folder '\' optitrack_files.name]);
        %opti_signal_wrist = opti_signal.sig1.Marker.BODY_WRST_RGT.Position_X;
        opti_signal_R_Wrist = opti_signal.sig1.Marker.BODY_WRST_RGT.Position_X ;%opti_signal.sig1.Marker.HEAD_MDL.Position_Z; %opti_signal.sig1.Marker.BODY_CHST.Position_Z;
        opti_signal_L_Shl = opti_signal.sig1.Marker.BODY_SHLD_LFT.Position_Y;
        opti_signal_M_Head = opti_signal.sig1.Marker.HEAD_MDL.Position_Z;
        opti_time_wrist = opti_signal.sig1.Time;

        opti_radar_x = opti_signal.sig1.Marker.RADAR_Marker1.Position_X;
        opti_radar_y = opti_signal.sig1.Marker.RADAR_Marker1.Position_Y;
        opti_radar_z = opti_signal.sig1.Marker.RADAR_Marker1.Position_Z;


    

        Fs_psg = 1;
        Fs_opti = 120;
        

    end
%% Optitrack displacement measurement in some body points
optitrack_displacement_R_Wrist = opti_movement(opti_signal.sig1.Marker.BODY_WRST_RGT);
optitrack_displacement_L_Shl = opti_movement(opti_signal.sig1.Marker.BODY_SHLD_LFT);
optitrack_displacement_M_Head = opti_movement(opti_signal.sig1.Marker.HEAD_MDL);
optitrack_displacement_Chest = opti_movement(opti_signal.sig1.Marker.BODY_CHST);

optitrack_chest_radar = opti_movement2(opti_signal.sig1.Marker.BODY_CHST,opti_signal.sig1.Marker.RADAR_Marker1);

%% Changes of Displacement
diff_R_Wrist = diff(optitrack_displacement_R_Wrist,1);
diff_L_Shl = diff(optitrack_displacement_L_Shl,1);
diff_M_Head = diff(optitrack_displacement_M_Head,1);
diff_Chest = diff(optitrack_displacement_Chest,1);

p1 = abs((diff_R_Wrist- min(diff_R_Wrist))/(max(diff_R_Wrist)-min(diff_R_Wrist)));
p2 = abs((diff_L_Shl- min(diff_L_Shl))/(max(diff_L_Shl)-min(diff_L_Shl)));
p3 = abs((diff_M_Head- min(diff_M_Head))/(max(diff_M_Head)-min(diff_M_Head)));
p4 = abs((diff_Chest- min(diff_Chest))/(max(diff_Chest)-min(diff_Chest)));


%% Automatical Delay amount detection - Radar-Optitrack-Video Synchronisation 
% choose a common sampling rate (usually the higher one)
Normalized_phase =(unwraped_whole_phase(1:length(t))-min(unwraped_whole_phase))/(max(unwraped_whole_phase)-min(unwraped_whole_phase));

chest_sig_norm = (optitrack_displacement_Chest-min(optitrack_displacement_Chest))/(max(optitrack_displacement_Chest)-min(optitrack_displacement_Chest));
%chest_sig_norm = detrend(chest_sig_norm);

M_Head_sig_norm = (optitrack_displacement_M_Head-min(optitrack_displacement_M_Head))/(max(optitrack_displacement_M_Head)-min(optitrack_displacement_M_Head));
%M_Head_sig_norm = detrend(M_Head_sig_norm);


L_Shl_sig_norm = (optitrack_displacement_L_Shl-min(optitrack_displacement_L_Shl))/(max(optitrack_displacement_L_Shl)-min(optitrack_displacement_L_Shl));
%L_Shl_sig_norm = detrend(L_Shl_sig_norm);


R_Wrist_sig_norm = (optitrack_displacement_R_Wrist-min(optitrack_displacement_R_Wrist))/(max(optitrack_displacement_R_Wrist)-min(optitrack_displacement_R_Wrist));
%R_Wrist_sig_norm = detrend(R_Wrist_sig_norm);




diff_phase = diff(Normalized_phase,1);
diff_phase = [diff_phase;0];

diff_chest = diff(chest_sig_norm,1);
diff_chest = [diff_chest;0];

fs_common = max(frame_rate, Fs_opti);

x_res = resample(diff_phase, fs_common, frame_rate);
y_res = resample(diff_chest, fs_common, Fs_opti);

[c, lags] = xcorr(y_res, x_res);   % correlate y relative to x
[~, idx] = max(c);                 % find the peak
lag_samples = lags(idx);           % lag in samples
delay_sec = lag_samples / fs_common;   % convert to seconds


% figure;
% plot(lags/fs_common, c, 'LineWidth', 1.5); hold on;
% plot(lag_samples/fs_common, c(idx), 'ro', 'MarkerFaceColor','r', 'MarkerSize', 8);
% 
% xlabel('Lag (seconds)');
% ylabel('Correlation coefficient');
% title('Cross-correlation between signals');
% grid on;




%% SHIFT p1–p4 by 8 seconds to the LEFT
shiftN = delay_sec;   
% 8 seconds delay = ldh
% 35 seconds delay = daa
shift_value = round(shiftN*Fs_opti);




M_Head_shift = M_Head_sig_norm(shift_value:end);
chest_shift = chest_sig_norm(shift_value:end);
L_Shl_shift = L_Shl_sig_norm(shift_value:end);
R_Wrist_shift = R_Wrist_sig_norm(shift_value:end);


p1_shifted = p1(shift_value:end);
p2_shifted = p2(shift_value:end);
p3_shifted = p3(shift_value:end);
p4_shifted = p4(shift_value:end);

%opti_time_shift = opti_time_wrist(1:length(p4_shifted));
minLen = min(length(chest_shift), length(opti_time_wrist));

chest_shift = chest_shift(1:minLen);
opti_time_shift = opti_time_wrist(1:minLen);

%% Only chest signal analysis
%y = hampel(unwraped_whole_phase);

%% RBM Detection based on the change in variance
windowSec = 5;
wlen = round(windowSec*Fs_opti);
movStd = movstd(p1_shifted, wlen, 'omitnan');


% figure,
% hold on
% plot(opti_time_shift,p1_shifted)
% plot(opti_time_shift,movStd)
% plot(opti_time_shift(1:end-1),abs(diff(movStd,1)),'c')


mask_flag = 1;
% mask1 = detect_peaks_and_regions(p1_shifted, Fs_opti, 'gh',mask_flag);
% mask2 = detect_peaks_and_regions(p2_shifted, Fs_opti, 'gh',mask_flag);
% mask3 = detect_peaks_and_regions(p3_shifted, Fs_opti, 'gh',mask_flag);
% mask4 = detect_peaks_and_regions(p4_shifted, Fs_opti, 'gh',mask_flag);

mask1 = detect_peaks_and_regions(M_Head_shift, Fs_opti, 'gh',mask_flag);
mask2 = detect_peaks_and_regions(L_Shl_shift, Fs_opti, 'gh',mask_flag);
mask3 = detect_peaks_and_regions(R_Wrist_shift, Fs_opti, 'gh',mask_flag);
mask4 = detect_peaks_and_regions(chest_shift, Fs_opti,'gh',mask_flag);


mask_total = mask3|mask4|mask2; %|mask5mask1|
mask_total = mask_total(1:length(opti_time_shift));

%figure, area(opti_time_shift,mask_total)

%% Portion Segmentation based on the assigned time
cc = bwconncomp(mask_total);
segments = regionprops(cc, 'PixelIdxList');

% Time vector for mask_total
t_mask = opti_time_shift(:);

RBM_regions = [];   % will store struct array
minRBMduration = 3; % minimum length in seconds
count = 0;

for i = 1:length(segments)
    idx = segments(i).PixelIdxList;
    
    % Start and end times in mask domain
    t_start = t_mask(idx(1));
    t_end   = t_mask(idx(end));
    
    % Duration of this RBM region
    duration = t_end - t_start;
    
    % Skip short RBM segments
    if duration < minRBMduration
        continue;
    end
    
    % Otherwise, keep it
    count = count + 1;
    RBM_regions(count).t_start = t_start;
    RBM_regions(count).t_end   = t_end;
end

% Extract radar-domain data for remaining RBM segments
for i = 1:length(RBM_regions)
    t_start = RBM_regions(i).t_start;
    t_end   = RBM_regions(i).t_end;
    
    idx_radar = (t >= t_start & t <= t_end);
    
    RBM_regions(i).phase_seg = unwraped_whole_phase(idx_radar);
    RBM_regions(i).I = I(idx_radar);
    RBM_regions(i).Q = Q(idx_radar);
    RBM_regions(i).Amp_seg  = Amplitude(idx_radar);
    RBM_regions(i).time_seg  = t(idx_radar);

    ph = RBM_regions(i).phase_seg;%unwrap(angle(Circle_filter(RBM_regions(i).I + 1j*RBM_regions(i).Q)));
    am = abs(RBM_regions(i).I + 1j*RBM_regions(i).Q);

    % Check Circle Filter effect
    %figure, hold on,plot(RBM_regions(1).I,RBM_regions(1).Q,'*');updated_sig = Circle_filter(RBM_regions(i).I + 1j*RBM_regions(i).Q);plot(real(updated_sig),imag(updated_sig),'r*')


    ph = ph - mean(ph, 'omitnan');
    %am = am - mean(am, 'omitnan');

    RBM_regions(i).unwraped_phase = ph;
    RBM_regions(i).detrend_Amp = am;


    % fs = frame_rate; 
    % NFFT = 4*length(ph);
    % f_axis = linspace(-fs/2,fs/2,NFFT);
    % figure, 
    % subplot(2,1,1), plot(ph)
    % subplot(2,1,2), plot(f_axis, abs(fftshift(fft(ph,NFFT)))),xlim([0,4])
    % pause()
    % close 


end

% Compute durations and shortest one
durations = arrayfun(@(s) s.t_end - s.t_start, RBM_regions);
[min_duration, idx] = min(durations);

fprintf('Shortest RBM segment (after filtering) = %.2f sec (Region %d)\n', ...
        min_duration, idx);



mask_inv = ~mask_total;
cc0 = bwconncomp(mask_inv);
segments0 = regionprops(cc0, 'PixelIdxList'); % Non-RBM regions

NonRBM_regions = [];
minDuration = 5;   % seconds

count = 0;

for i = 1:length(segments0)
    idx = segments0(i).PixelIdxList;
    
    t_start = t_mask(idx(1));
    t_end   = t_mask(idx(end));
    
    % Duration of this segment
    duration = t_end - t_start;
    
    % Skip if shorter than threshold
    if duration < minDuration
        continue;
    end
    
    % Otherwise keep the segment
    idx_radar = (t >= t_start & t <= t_end);
    
    count = count + 1;
    NonRBM_regions(count).t_start   = t_start;
    NonRBM_regions(count).t_end     = t_end;
    NonRBM_regions(count).phase_seg = unwraped_whole_phase(idx_radar);
    NonRBM_regions(count).I = I(idx_radar);
    NonRBM_regions(count).Q = Q(idx_radar);
    NonRBM_regions(count).Amp_seg  = Amplitude(idx_radar);
    NonRBM_regions(count).time_seg  = t(idx_radar);

    ph = NonRBM_regions(count).phase_seg;%unwrap(angle(Circle_filter(NonRBM_regions(count).I + 1j*NonRBM_regions(count).Q)));
    am = abs(NonRBM_regions(count).I + 1j*NonRBM_regions(count).Q);

    % fs = frame_rate; 
    % NFFT = 4*length(ph);
    % f_axis = linspace(-fs/2,fs/2,NFFT);
    % figure, 
    % subplot(2,1,1), plot(ph)
    % subplot(2,1,2), plot(f_axis, abs(fftshift(fft(ph,NFFT)))),xlim([0,4])
    % pause()
    % close 
    % Check Circle Filter effect
    %figure, hold on,plot(RBM_regions(1).I,RBM_regions(1).Q,'*');updated_sig = Circle_filter(RBM_regions(i).I + 1j*RBM_regions(i).Q);plot(real(updated_sig),imag(updated_sig),'r*')
  

    ph = ph - mean(ph, 'omitnan');
    %am = am - mean(am, 'omitnan');

    NonRBM_regions(count).unwraped_phase = ph;
    NonRBM_regions(count).detrend_Amp = am;
end


%%

figure; hold on; grid on;

%% ===========================
%  Plot RAFDAR + Optitrack signals
% ===========================

phase_norm = (unwraped_whole_phase(1:length(t)) - min(unwraped_whole_phase)) ./ ...
    (max(unwraped_whole_phase) - min(unwraped_whole_phase));

Amp_norm  = (Amplitude(1:length(t)) - min(Amplitude)) ./ ...
    (max(Amplitude) - min(Amplitude));

plot(t, phase_norm, 'LineWidth',1.5,'DisplayName','Radar Phase');
plot(t, Amp_norm - 1, 'LineWidth',1.5,'DisplayName','Radar Amplitude');
plot(opti_time_shift,chest_shift-2,'DisplayName','Chest sig')
plot(opti_time_shift,M_Head_shift-3,'DisplayName','Head')
plot(opti_time_shift,L_Shl_shift-4,'DisplayName','Shoulder')
plot(opti_time_shift,R_Wrist_shift-5,'DisplayName','Wrist')
plot(t, (I+1j*Q)-6-1j*6,'LineWidth',1.5,'DisplayName','Cmplex Signal')
% plot(opti_time_shift, p1_shifted - 2, 'DisplayName','Wrist');
% plot(opti_time_shift, p2_shifted - 3, 'DisplayName','Shoulder');
% plot(opti_time_shift, p3_shifted - 4, 'DisplayName','Head');
% plot(opti_time_shift, p4_shifted - 5, 'DisplayName','Chest');

xlabel("Time (s)");
title("Signals With RBM / Non-RBM Highlights");
%legend('Radar Phase','Radar Disp','Chest','Shoulder','Head','Wrist');
yl = ylim;

%% ==================================
%  Draw RBM Regions (RED, Transparent)
% ==================================

for i = 1:length(RBM_regions)

    x1 = RBM_regions(i).t_start;
    x2 = RBM_regions(i).t_end;
    
    patch(...
        [x1 x2 x2 x1], ...
        [yl(1) yl(1) yl(2) yl(2)], ...
        'r', ...
        'FaceAlpha', 0.15, ...
        'EdgeColor', 'none','HandleVisibility','off');
end
box on
%% ==================================
%  Draw Non-RBM Regions (GREEN, Transparent)
% ==================================

for i = 1:length(NonRBM_regions)

    x1 = NonRBM_regions(i).t_start;
    x2 = NonRBM_regions(i).t_end;
    
    patch(...
        [x1 x2 x2 x1], ...
        [yl(1) yl(1) yl(2) yl(2)], ...
        'g', ...
        'FaceAlpha', 0.15, ...
        'EdgeColor', 'none','HandleVisibility','off');
end

%% Send rectangles to bottom
uistack(findobj(gca,'Type','patch'),'bottom');
legend('show');






%% Breaking the RBM/Non-RBM portions into tiles

% tileSize = 5;     % seconds
% tileOverlap = 0;  % seconds

safetyMargin = 0.5;
minTileSec   = 2;

tileSize = max(minTileSec, min_duration - safetyMargin);
tileOverlap = 0; %0.5 * tileSize;


RBM_tiles = split_into_tiles(RBM_regions, tileSize, tileOverlap);

fprintf("RBM tiles created: %d\n", length(RBM_tiles));

NonRBM_tiles = split_into_tiles(NonRBM_regions, tileSize, tileOverlap);

fprintf("Non-RBM tiles created: %d\n", length(NonRBM_tiles));

%% Dataset preparation for deep learning: amplitude + unwrapped phase
% Each observation has 256 time samples and two channels:
%   channel 1: amplitude of the circle-corrected radar signal
%   channel 2: unwrapped, per-tile mean-centered phase

for k = 1:numel(RBM_tiles)

    AMP = RBM_tiles(k).disp(:);     % Amplitude of the tile
    PH  = RBM_tiles(k).phase(:);    % Unwrapped phase of the tile

    if numel(AMP) < 20 || numel(PH) < 20
        continue
    end

    AMP_res = resample(AMP, targetLen, numel(AMP));
    PH_res  = resample(PH,  targetLen, numel(PH));
    PH_res  = PH_res - mean(PH_res);  % Remove per-tile phase offset

    sample = [AMP_res(:), PH_res(:)]; % targetLen x 2 [amplitude, phase]

    sample_idx = sample_idx + 1;
    X_cell{sample_idx} = sample;
    Y_all(sample_idx,1) = 1;        % RBM
    file_id_all(sample_idx,1) = file_id;

    t_tile = RBM_tiles(k).t_seg(:);
    chest_tile = interp1(opti_time_shift, chest_shift, ...
                         t_tile, 'linear','extrap');

    meta_all(sample_idx).time       = t_tile;
    meta_all(sample_idx).phase      = PH;
    meta_all(sample_idx).amp        = AMP;
    meta_all(sample_idx).label      = 1;
    meta_all(sample_idx).file       = file_counter;
    meta_all(sample_idx).chest      = chest_tile;
    meta_all(sample_idx).chest_time = t_tile;
    meta_all(sample_idx).fs_opti    = Fs_opti;
    meta_all(sample_idx).tile_id    = k;
end

for k = 1:numel(NonRBM_tiles)

    AMP = NonRBM_tiles(k).disp(:);    % Amplitude of the tile
    PH  = NonRBM_tiles(k).phase(:);   % Unwrapped phase of the tile

    if numel(AMP) < 20 || numel(PH) < 20
        continue
    end

    AMP_res = resample(AMP, targetLen, numel(AMP));
    PH_res  = resample(PH,  targetLen, numel(PH));
    PH_res  = PH_res - mean(PH_res);  % Remove per-tile phase offset

    sample = [AMP_res(:), PH_res(:)]; % targetLen x 2 [amplitude, phase]

    sample_idx = sample_idx + 1;
    X_cell{sample_idx} = sample;
    Y_all(sample_idx,1) = 0;         % Non-RBM
    file_id_all(sample_idx,1) = file_id;

    t_tile = NonRBM_tiles(k).t_seg(:);
    chest_tile = interp1(opti_time_shift, chest_shift, ...
                         t_tile, 'linear','extrap');

    meta_all(sample_idx).time       = t_tile;
    meta_all(sample_idx).phase      = PH;
    meta_all(sample_idx).amp        = AMP;
    meta_all(sample_idx).label      = 0;
    meta_all(sample_idx).file       = file_counter;
    meta_all(sample_idx).chest      = chest_tile;
    meta_all(sample_idx).chest_time = t_tile;
    meta_all(sample_idx).fs_opti    = Fs_opti;
    meta_all(sample_idx).tile_id    = k;
end

%%
%te = 36;
if checkTiles == 1
    for te = 1 : length(RBM_tiles)
        figure,
        subplot(2,2,1)
        plot(RBM_tiles(te).t_seg, RBM_tiles(te).phase)
        xlabel('Time [s]')
        ylabel('Phase')
        title('Phase of RBM portion')
        
        subplot(2,2,2)
        plot(RBM_tiles(te).t_seg, RBM_tiles(te).disp)
        xlabel('Time [s]')
        ylabel('Amplitude')
        title('Amplitude of RBM portion')
        
        subplot(2,2,3)
        plot(NonRBM_tiles(te).t_seg, NonRBM_tiles(te).phase,'r')
        xlabel('Time [s]')
        ylabel('Phase')
        title('Phase of Non-RBM portion')
        
        subplot(2,2,4)
        plot(NonRBM_tiles(te).t_seg, NonRBM_tiles(te).disp,'r')
        xlabel('Time [s]')
        ylabel('Amplitude')
        title('Amplitude of Non-RBM portion')
        pause;
        close 
    
    end
end 
%% Plot the RBM/NonRBM regions
if check_regions == 1
    figure,
    for i = 1 : length(RBM_regions)
        plot(RBM_regions(i).time_seg, RBM_regions(i).phase_seg)
        title('RMB Regions')
        pause(1)
        close 
    end
    
    for i = 1 : length(NonRBM_regions)
        plot(NonRBM_regions(i).time_seg, NonRBM_regions(i).phase_seg)
        title('NonRBM Regions')
        pause(1)
        close
    end
end


end

%% Saving the Dataset
N = length(X_cell);
X_all = zeros(N, targetLen, 2);

for i = 1:N
    X_all(i,:,:) = reshape(X_cell{i}, 1, targetLen, 2);
end
% Channel layout: X_all(sample, time, channel), channel 1 = amplitude, channel 2 = phase

% train_idx = file_id_all <= 4;   % first 4 files
% test_idx  = file_id_all > 4;    % last 2 files

train_files = [1 2 3 4];
test_files  = [5 6];

train_idx = ismember(file_id_all, train_files);
test_idx  = ismember(file_id_all, test_files);

X_train = X_all(train_idx,:,:);
Y_train = Y_all(train_idx);
meta_train = meta_all(train_idx);

X_test  = X_all(test_idx,:,:);
Y_test  = Y_all(test_idx);
meta_test = meta_all(test_idx);

save('RBM_Amplitude_Phase_dataset_train.mat', ...
    'X_train','Y_train','meta_train','-v7.3');

save('RBM_Amplitude_Phase_dataset_test.mat', ...
    'X_test','Y_test','meta_test','-v7.3');

%% Function for tile instructing
function tiles = split_into_tiles(region_struct, tileSize, tileOverlap)

    tiles = [];
    count = 0;

    for i = 1:length(region_struct)

        tvec   = region_struct(i).time_seg(:);
        phase  = region_struct(i).unwraped_phase(:);
        Amplitude   = region_struct(i).detrend_Amp(:);

        if length(tvec) < 2
            continue; % bad region
        end

        % Sampling frequency from time spacing
        dt = mean(diff(tvec));
        fs_local = 1/dt;

        % Required number of samples per tile and overlap
        N  = round(tileSize     * fs_local);
        O  = round(tileOverlap  * fs_local);

        % Start indices of each tile
        starts = 1: (N-O) : (length(tvec)-N+1);

        for s = 1:length(starts)
            idx = starts(s) : starts(s)+N-1;

            count = count + 1;
            tiles(count).t_seg   = tvec(idx);
            tiles(count).phase   = phase(idx);
            tiles(count).disp    = Amplitude(idx);
            tiles(count).I = region_struct(i).I(idx);
            tiles(count).Q = region_struct(i).Q(idx);

            % 
            % ph= phase(idx);
            % fs = fs_local; 
            % NFFT = 4*length(ph);
            % f_axis = linspace(-fs/2,fs/2,NFFT);
            % figure, 
            % subplot(2,1,1), plot(ph)
            % subplot(2,1,2), plot(f_axis, abs(fftshift(fft(ph,NFFT)))),xlim([0,4])
            % pause()
            % close 


            % record source region index (optional)
            tiles(count).parentRegion = i;
        end
    end
end

%% Function for Segmentation 0-1


function mask = detect_peaks_and_regions(sig, fs, name,flag)
    if size(sig,2)>1, sig = sig(:); end

    % 1) Peak detection
    minHeight = prctile(abs(sig), 95);   % height threshold (adapt)
    minProminence = std(sig)*1.5;       % adjust multiplier
    minDistance = round(3*fs);        % 0.2 sec refractory, change as needed

    [pks, locs, w, p] = findpeaks(sig, 'MinPeakHeight', minHeight, ...
                                  'MinPeakProminence', minProminence, ...
                                  'MinPeakDistance', minDistance);

    % 2) Moving-window variance / std
    windowSec = 5.0;                    % 2 seconds (adjust)
    wlen = round(windowSec*fs);
    if mod(wlen,2)==0, wlen = wlen+1; end
    movStd = movstd(sig, wlen, 'omitnan');

    % 3) Adaptive threshold for "outstanding" regions
    med = median(movStd);
    madval = median(abs(movStd - med));
    k = 6; % sensitivity: increase to detect fewer segments
    thresh = med + k*madval;

    % alternative: use percentile
    % thresh = prctile(movStd, 99);

    mask = movStd > thresh;

    % 4) merge small gaps and remove very short regions
    minRegionSamples = round(1*fs); % remove segments < 5s
    mask = imclose(mask, ones(round(5*fs),1)); % fill very short gaps (4s)
    cc = bwconncomp(mask);
    segs = regionprops(cc, 'PixelIdxList', 'BoundingBox');

    validSegs = {};
    for i=1:length(segs)
        if numel(segs(i).PixelIdxList) >= minRegionSamples
            validSegs{end+1} = segs(i).PixelIdxList;
        end
    end

%% --- SHRINK DETECTED REGIONS -----------------------------------------
shrinkSec = 0.3;         % seconds on each side of movement center
shrinkSamples = round(shrinkSec * fs);

smallSegs = cell(size(validSegs));

for i = 1:length(validSegs)
    idx = validSegs{i};
    
    % find the "center" = max std index inside this segment
    [~, localMaxIdx] = max(movStd(idx));
    center = idx(localMaxIdx);
    
    % shrink to small window around center
    startIdx = max(1, center - shrinkSamples);
    endIdx   = min(length(sig), center + shrinkSamples);

    smallSegs{i} = startIdx:endIdx;
end

validSegs = smallSegs;   % overwrite large segments with small ones


end


%% Magnitude of optitrack displacement in 3D 
function optitrack_displacement = opti_movement(sig)
    x = sig.Position_X;
    y = sig.Position_Y;
    z = sig.Position_Z;

    optitrack_displacement = sqrt(x.^2 + y.^2 + z.^2);

end

function optitrack_displacement = opti_movement2(sig1,sig2)
    x1 = sig1.Position_X;
    y1 = sig1.Position_Y;
    z1 = sig1.Position_Z;

    x2 = sig2.Position_X;
    y2 = sig2.Position_Y;
    z2 = sig2.Position_Z;


    optitrack_displacement = sqrt((x1-x2).^2 + (y1-y2).^2 + (z1-z2).^2);

end

%% Highpass filter to compensate the DC value

function filtered_raw_data = fir1_highpass_operator(raw_signal,filterOrder, cut_off_freq) % linear trend omitter
    [b, a] = butter(4, 0.01, 'high');
    filtered_raw_data = filtfilt(b, a, raw_signal);

end


function x_hp = adaptive_region_hpf(x, Fs)
% Adaptive HPF removing DC based on region length

N = length(x);
T = N / Fs;

alpha = 1;                     % scaling factor (0.5–1 safe)
fc = alpha / T;                % adaptive cutoff (Hz)

beta = exp(-2*pi*fc/Fs);

b = [1 -1];
a = [1 -beta];

x_hp = filtfilt(b, a, x);      % zero-phase
end


function output =  Circle_filter(complex_signal)
    % complex_signal =complex_signal';
    I = real(complex_signal);
    Q = imag(complex_signal);
    A = [2*I(:), 2*Q(:), ones(length(I),1)];
    B = I(:).^2 + Q(:).^2;
    X = A \ B;  % Solve linear system

    dcI = X(1);
    dcQ = X(2);
    I_corr = I - dcI;
    Q_corr = Q - dcQ;

    output = I_corr+1j*Q_corr;
end

%% Feature Extraction 
function feat = extract_tile_features_all(x, fs)

x = x(:);

% --- Amplitude ---
f_rms = rms(x);
%f_var = var(x);
w = fs*1;
v = movvar(x,w);

f_var = mean(v(v > prctile(v,85)));   % only RBM-like samples

f_rbm_coverage = sum(v > prctile(v,85)) / length(v);


f_ptp = max(x) - min(x);
f_max = max(abs(x));
f_peak_ratio = f_max / (f_rms + eps);

% --- Local variance burst ---
w = round(0.3*fs);
v = movvar(x, w);
f_var_peak  = max(v);
f_var_ratio = max(v) / (mean(v) + eps);

% --- Dynamics ---
dx = diff(x);
ddx = diff(dx);

f_dx_rms = rms(dx);
f_dx_var = var(dx);
f_jerk   = max(abs(ddx));

% --- Sparsity ---
thr = 2*std(x);
f_sparse = sum(abs(x) > thr) / length(x);

feat = [ ...
    f_rms, ...
    f_var, ...
    f_ptp, ...
    f_max, ...
    f_var_peak, ...
    f_dx_rms, ...
    f_dx_var, ...
    f_rbm_coverage,...
    f_jerk];
end



function draw_mask_patches(t, mask, color, alpha)

mask = mask(:)';
t = t(:)';

cc = bwconncomp(mask);
for i = 1:cc.NumObjects
    idx = cc.PixelIdxList{i};
    x1 = t(idx(1));
    x2 = t(idx(end));

    patch([x1 x2 x2 x1], ...
          [0 0 1 1], ...
          color, ...
          'FaceAlpha', alpha, ...
          'EdgeColor', 'none');
end
end


function segments = break_into_fixed_segments(tiles, segSec, fs)

segments = {};
count = 0;

N = round(segSec * fs);

for i = 1:length(tiles)

    x = tiles(i).disp(:);

    if length(x) < N
        % use entire tile if slightly shorter
        count = count + 1;
        segments{count} = x;
        continue
    end

    numSeg = floor(length(x)/N);

    for k = 1:numSeg
        idx = (k-1)*N + (1:N);

        count = count + 1;
        segments{count} = x(idx);
    end
end
end


%%
%% Tile circle filtering
function [phase_tiles, sig_tiles, time_tiles, phase_recon, sig_recon] = circle_phase_portions(I,Q,t,fs)

    
    winSec = 20;
    hopSec = 1;

    winLen = round(winSec*fs);
    hopLen = round(hopSec*fs);

    N = length(I);
    numWin = floor((N-winLen)/hopLen)+1;

    phase_tiles = cell(numWin,1);
    sig_tiles   = cell(numWin,1);
    time_tiles  = cell(numWin,1);

    % reconstruction buffers
    sig_recon   = zeros(N,1);
    phase_recon = zeros(N,1); 
    count       = zeros(N,1);


    for k = 1:numWin

    startIdx = (k-1)*hopLen + 1;
    idx = startIdx : startIdx+winLen-1;

    % portion
    Iseg = I(idx);
    Qseg = Q(idx);

    % %% ===== FIGURE 1: RAW IQ =====
    % figure('Color','w'); 
    % plot(Iseg/1e3, Qseg/1e3, '*','LineWidth',1.5);
    % 
    % xlabel('I [V]','FontSize',20,'FontWeight','bold');
    % ylabel('Q [V]','FontSize',20,'FontWeight','bold');
    % 
    % lgd = legend('Raw IQ');
    % set(lgd,'FontSize',20,'FontWeight','bold');
    % 
    % set(gca,'FontSize',20,'FontWeight','bold','LineWidth',1.5);
    % grid on; box on;

    %% =============================
    sig = Circle_filter(Iseg + 1j*Qseg);

    % %% ===== FIGURE 2: FILTERED IQ =====
    % figure('Color','w'); 
    % plot(real(sig)/1e3, imag(sig)/1e3, '*','LineWidth',1.5);
    % 
    % xlabel('I [V]','FontSize',20,'FontWeight','bold');
    % ylabel('Q [V]','FontSize',20,'FontWeight','bold');
    % 
    % lgd = legend('Filtered IQ');
    % set(lgd,'FontSize',20,'FontWeight','bold');
    % 
    % set(gca,'FontSize',20,'FontWeight','bold','LineWidth',1.5);
    % grid on; box on;
    % 
    % %% WAIT + CLOSE
    % waitforbuttonpress;
    % close all;

    %% =============================
    ph  = unwrap(angle(sig));

    % store tiles
    sig_tiles{k}   = sig;
    phase_tiles{k} = ph;
    time_tiles{k}  = t(idx);

    % reconstruct by overlap-adding
    sig_recon(idx)   = sig_recon(idx)   + sig;
    phase_recon(idx) = phase_recon(idx) + ph;
    count(idx)       = count(idx) + 1;
end

count(count==0)=1;

sig_recon   = sig_recon ./ count;
phase_recon = phase_recon ./ count; 
    % for k = 1:numWin
    % 
    %     startIdx = (k-1)*hopLen + 1;
    %     idx = startIdx : startIdx+winLen-1;
    % 
    %     % portion
    %     Iseg = I(idx);
    %     Qseg = Q(idx);
    % 
    %    figure, plot(Iseg/1e3,Qseg/1e3,'*'),ylabel('I [v]'),xlabel('Q [v]')
    % 
    %     sig = Circle_filter(Iseg + 1j*Qseg);
    % 
    %   figure, plot(real(sig)/1e3,imag(sig)/1e3,'*'),ylabel('I [v]'),xlabel('Q [v]')
    % 
    %     waitforbuttonpress;   % Wait for key press
    % 
    %     close(gcf);           % Close current figure
    % 
    %     close all;
    %     ph  = unwrap(angle(sig));
    %     %ph  = ph - mean(ph,'omitnan');
    % 
    %     % store tiles
    %     sig_tiles{k}   = sig;
    %     phase_tiles{k} = ph;
    %     time_tiles{k}  = t(idx);
    % 
    %     % reconstruct by overlap-adding
    %     sig_recon(idx)   = sig_recon(idx)   + sig;
    %     phase_recon(idx) = phase_recon(idx) + ph;
    %     count(idx)       = count(idx) + 1;
    % end
    % 
    % count(count==0)=1;
    % 
    % sig_recon   = sig_recon ./ count;
    % phase_recon = phase_recon ./ count;
end