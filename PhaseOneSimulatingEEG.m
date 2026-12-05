%% BBAR EEG PIPELINE BENCHMARK
% Stage 1: Simulated EEG using SEREEGA and HArtMuT

%% 1. Configuration
cd('E:\BBAR_Pipeline')
cfg.N           = 20;
cfg.duration    = 20*60;
cfg.fs          = 500;
cfg.nBrain      = 40;
cfg.nMuscle     = 10;
cfg.nEye        = 3; % Blink, vertical movement, horizontal movement.
cfg.nEvents     = 300;
cfg.seed        = 20261125;
cfg.saveArtifacts = false; % Enable if Phase Three artifact-family measures are needed.
% Participant-level positive gains use mean-one lognormal draws (CV = SD/mean).
% Peak latencies and widths remain fixed at the requested 80/110 ms and 30 ms.
cfg.variation = struct('erpAmplitudeCV',0.20,'brainGainCV',0.20, ...
    'artifactGainCV',0.25,'eyeRateCV',0.25,'frequencySD',0.4, ...
    'eventJitterSeconds',0.5);

% ERP latencies are relative to event onset, in ms.
% SEREEGA peakWidth is the full six-sigma width, not FWHM.
cfg.erp.N100 = struct('peakLatency',80, 'peakWidth',30, 'peakAmplitude',-5);       % source amplitude in uV
cfg.erp.P100 = struct('peakLatency',110, 'peakWidth',30, 'peakAmplitude',5);
cfg.erp.conditionAmplitude = [-7 -5;7 5]; % ERP x condition (A, B)
cfg.erp.sourceRows = [10 11];    % central N100 and occipital P100

cfg.SNR         = [5 1 -5];
cfg.noiseLabels = {'Low','Medium','High'};

cfg.headmodel   = 'NYhead_small';
cfg.montage     = 'S64';
cfg.output      = fullfile(pwd,'BBAR_SimulatedEEG');

if ~exist(cfg.output,'dir')
    mkdir(cfg.output);
end

%% 2. Load HArtMuT head model through SEREEGA

lf = lf_generate_fromhartmut(cfg.headmodel,'montage',cfg.montage);

atlas = string(lf.atlas);
nChan = numel(lf.chanlocs);

% Identify available anatomical sources
brainPool = find(startsWith(atlas,"Brain_"));
eyeVPool = find(contains(atlas,"EyeCornea") & contains(atlas,"vertical"));
eyeHPool = find(contains(atlas,"EyeCornea") & contains(atlas,"horizontal"));
musclePool = find(contains(atlas,"Muscle"));

assert(numel(brainPool)>=cfg.nBrain);
assert(numel(eyeVPool)>=2);
assert(numel(eyeHPool)>=1);
assert(cfg.nEye==3);
assert(numel(musclePool)>=cfg.nMuscle);

save(fullfile(cfg.output,'Configuration.mat'), 'cfg','lf','-v7.3');

%% 3. Generate participants

for p = 1:cfg.N
    rng(cfg.seed+p,'twister');
    participant = struct();
    participant.brainGain = positiveGain(cfg.variation.brainGainCV,1);
    participant.erpGain = positiveGain(cfg.variation.erpAmplitudeCV,2);
    participant.eyeGain = positiveGain(cfg.variation.artifactGainCV,3);
    participant.eyeRate = [15 10 20].*positiveGain(cfg.variation.eyeRateCV,3);
    participant.muscleGain = positiveGain(cfg.variation.artifactGainCV,cfg.nMuscle);
    participant.lineGain = positiveGain(cfg.variation.artifactGainCV,1);
    participant.motionGain = positiveGain(cfg.variation.artifactGainCV,1);
    participant.sensorGain = positiveGain(cfg.variation.artifactGainCV,1);
    fprintf('\nGenerating participant %02d/%02d\n', p,cfg.N);

    out = fullfile(cfg.output,sprintf('sub-%02d',p));

    if ~exist(out,'dir')
        mkdir(out);
    end

    fs = cfg.fs;
    n = round(cfg.duration*fs);
    t = (0:n-1)/fs;

    % 3.1 Select anatomical generators
    brainIdx = brainPool(randperm(numel(brainPool),cfg.nBrain));

    % Select anatomically meaningful locations
    % for oscillatory and ERP generators
    regions = ["Occipital","Frontal","Precentral", ...
               "Parietal","Occipital","Frontal", ...
               "Precentral","Parietal","Frontal", ...
               "Temporal"];

    for k = 1:numel(regions)
        pool = brainPool(contains(atlas(brainPool), regions(k),'IgnoreCase',true));
        pool = setdiff(pool,brainIdx);

        if ~isempty(pool)
            brainIdx(k) = pool(randi(numel(pool)));
        end
    end

    % Reserve distinct anatomical generators for the two ERPs.
    erpPools = {brainPool(contains(atlas(brainPool),"Precentral") | contains(atlas(brainPool),"Postcentral")), brainPool(contains(atlas(brainPool),"Occipital"))};
    assert(cfg.nBrain>=max(cfg.erp.sourceRows));
    for k = 1:numel(cfg.erp.sourceRows)
        row = cfg.erp.sourceRows(k);
        otherRows = setdiff(1:cfg.nBrain,row);
        pool = setdiff(erpPools{k},brainIdx(otherRows));
        assert(~isempty(pool),'No anatomical source available for ERP %d.',k);
        brainIdx(row) = pool(randi(numel(pool)));
    end

    % Select ocular and muscular generators
    eyeVIdx = eyeVPool(randperm(numel(eyeVPool),2));
    eyeHIdx = eyeHPool(randi(numel(eyeHPool)));
    muscleIdx = musclePool(randperm(numel(musclePool),cfg.nMuscle));
    sourceIdx = [brainIdx(:);eyeVIdx(:); eyeHIdx(:);muscleIdx(:)];

    % 3.2 Obtain source projections
    Araw = zeros(nChan,numel(sourceIdx));

    for k = 1:numel(sourceIdx)
        a = lf_get_projection(lf,sourceIdx(k));
        a = a(:);
        assert(numel(a)==nChan);
        assert(all(isfinite(a)) && norm(a)>0);
        Araw(:,k) = a;
    end

    % Normalize spatial RMS of individual projections
    A = Araw./sqrt(mean(Araw.^2,1));
    Abrain = single(A(:,1:cfg.nBrain));
    Aart   = single(A(:,cfg.nBrain+1:end));

    % 3.3 Generate experimental events
    eventSamples = round(linspace(2*fs,n-2*fs,cfg.nEvents));
    jitter = round(cfg.variation.eventJitterSeconds*fs*(2*rand(1,cfg.nEvents)-1));
    eventSamples = sort(eventSamples+jitter);
    assert(all(diff(eventSamples)>round(1.5*fs)) && ...
        eventSamples(1)>round(0.5*fs) && eventSamples(end)+round(fs)<=n, ...
        'Event timing must leave room for nonoverlapping epochs.');
    participant.eventJitterSamples = jitter;
    condition = mod(randperm(cfg.nEvents),2)+1;
    events = table(eventSamples(:), (eventSamples(:)-1)/fs,condition(:), 'VariableNames',{'Sample','Time','Condition'});

    % 3.4 Generate neural activity
    S = zeros(cfg.nBrain,n,'single');
    feature = repmat("Background",cfg.nBrain,1);

    % Background 1/f activity
    for k = 1:cfg.nBrain
        exponent = 0.8+0.4*rand;
        amplitude = participant.brainGain*(1.5+2*rand);

        S(k,:) = single(amplitude * coloredNoise(n,exponent));
    end

    % Oscillatory generators
    freq = [10 6 20 38 10 6 20 20];
    feature(1:8) = ["Alpha","Theta","Beta","Gamma", ...
                    "Alpha","Theta","Beta","Beta"];

    trueFrequency = nan(cfg.nBrain,1);

    for k = 1:numel(freq)
        f = freq(k)+cfg.variation.frequencySD*randn;
        trueFrequency(k) = f;
        phase = 2*pi*f*t+cumsum(0.03*randn(1,n));
        envelope = max(1+0.3*coloredNoise(n,2),0);
        S(k,:) = S(k,:)+single(4*participant.brainGain*envelope.*sin(phase));
    end

    % Slow cortical potentials
    feature(9) = "SlowPotential";
    S(9,:) = S(9,:)+single(participant.brainGain*(5*sin(2*pi*0.3*t)+2*sin(2*pi*0.08*t)));

    % 3.5 Generate experimental effects
    feature(cfg.erp.sourceRows) = ["N100";"P100"];
    offsets = -round(0.5*fs):round(fs);
    tau = offsets/fs;

    % SEREEGA measures latency from epoch start, so add the baseline.
    % Include the final sample in the epoch length (-500 to +1000 ms).
    epochStartMs = 1000*tau(1);
    epochLengthMs = 1000*numel(offsets)/fs;
    epochs = struct('n',1,'srate',fs,'length',epochLengthMs);
    erpDefinitions = {cfg.erp.N100,cfg.erp.P100};
    erpClasses = cell(2,2);
    erpWaveforms = zeros(2,numel(offsets),2,'single');
    for k = 1:numel(erpDefinitions)
        for c = 1:2
            erp = erpDefinitions{k};
            erp.peakLatency = erp.peakLatency-epochStartMs;
            erp.peakAmplitude = cfg.erp.conditionAmplitude(k,c)*participant.erpGain(k);
            erp = utl_check_class(erp,'type','erp');
            erpClasses{k,c} = erp;
            wave = generate_signal_fromclass(erp,epochs,'baseonly',1);
            assert(numel(wave)==numel(offsets));
            [~,peakSample] = max(abs(wave));
            assert(abs(1000*tau(peakSample)-erpDefinitions{k}.peakLatency)<1000/fs/2);
            erpWaveforms(k,:,c) = single(wave);
        end
    end

    for e = 1:height(events)
        idx = events.Sample(e)+offsets;
        isA = events.Condition(e)==1;

        % N100: larger negative amplitude in condition A.
        % P100: positive amplitude; condition contrast follows cfg.erp.
        S(cfg.erp.sourceRows,idx) = S(cfg.erp.sourceRows,idx)+ ...
            erpWaveforms(:,:,events.Condition(e));

        % Alpha: increased power in condition A
        env = exp(-0.5*((tau-0.4)/0.18).^2);
        S(1,idx) = S(1,idx)+single(participant.brainGain*(1+3*isA)*env.*sin(2*pi*trueFrequency(1)*tau+2*pi*rand));
    end

    % 3.6 Generate clean EEG
    Xclean = Abrain*S;

    % 3.7 Generate physiological artifacts
    Sart = zeros(cfg.nEye+cfg.nMuscle,n,'single');

    % Three separately generated ocular time courses and spatial projections.
    % These are simulated sources, not a guarantee of three recovered ICs.
    blink = pulseTrain(n,fs,participant.eyeRate(1),0.08);
    veog = pulseTrain(n,fs,participant.eyeRate(2),0.15);
    heog = pulseTrain(n,fs,participant.eyeRate(3),0.20);
    Sart(1,:) = single(25*participant.eyeGain(1)*blink);
    Sart(2,:) = single(20*participant.eyeGain(2)*veog);
    Sart(3,:) = single(20*participant.eyeGain(3)*heog);

    % Facial and neck muscle activity
    for k = 1:cfg.nMuscle
        emg = bandpass(randn(1,n),[25 150],fs);
        envelope = abs(pulseTrain(n,fs,10+20*rand,0.4));
        Sart(cfg.nEye+k,:) = single(15*participant.muscleGain(k)*emg.*(0.05+envelope));
    end

    Xeye = Aart(:,1:cfg.nEye)*Sart(1:cfg.nEye,:);
    Xmus = Aart(:,cfg.nEye+1:end)*Sart(cfg.nEye+1:end,:);

    % 3.8 Generate technical artifacts
    % 50 Hz line noise and harmonics
    lineMap = single(0.5+rand(nChan,1));
    Xline = participant.lineGain*lineMap*single(2*sin(2*pi*50*t) + 0.4*sin(2*pi*100*t));

    % No bad channels or electrode drift. Keep zero-valued fields for
    % compatibility with saved artifact names and downstream comparisons.
    badChannels = [];
    Xbad = zeros(nChan,n,'single');
    Xdrift = zeros(nChan,n,'single');

    % Intermittent movement artifacts
    Xmotion = zeros(nChan,n,'single');

    for k = 1:8
        a = single(randn(nChan,1));
        movement = pulseTrain(n,fs,4,0.5);
        Xmotion = Xmotion+a*single(3*participant.motionGain*movement);
    end

    % Background sensor noise
    Xsensor = single(0.4*participant.sensorGain*randn(nChan,n));

    % 3.9 Combine artifacts
    Xnoise = Xeye + Xmus + Xline + Xdrift + Xbad + Xmotion + Xsensor;

    Psignal = signalPower(Xclean);
    Pnoise  = signalPower(Xnoise);

    % 3.10 Store ground truth
    GT = struct();
    GT.participant   = p;
    GT.seed          = cfg.seed+p;
    GT.fs            = fs;
    GT.events        = events;
    GT.participantParameters = participant;
    GT.eyeSourceRows = cfg.nBrain+(1:cfg.nEye);
    GT.eyeSourceNames = ["Blink","VerticalMovement","HorizontalMovement"];
    GT.eyeTemporalRank = rank(double(Sart(1:cfg.nEye,:)));
    GT.eyeProjectionRank = rank(double(Aart(:,1:cfg.nEye)));

    % Anatomical information
    GT.sourceIdx     = sourceIdx;
    GT.sourcePos     = lf.pos(sourceIdx,:);
    GT.sourceAtlas   = atlas(sourceIdx);
    GT.chanlocs      = lf.chanlocs;
    % SEREEGA rotates electrodes to EEGLAB axes but leaves sources in MNI.
    % DIPFIT rotates electrodes back; never rotate GT.sourcePos with that vector.
    GT.coordinates = struct('sourceFrame','MNI','sourceUnit','mm', ...
        'electrodeFrame','EEGLAB: X anterior, Y left, Z superior', ...
        'electrodeToMNI',[0 0 0 0 0 -pi/2 1 1 1]);

    % Store the inverse SEREEGA axis conversion as a geometry audit reference.
    GT.electrodePosMNI = [-[lf.chanlocs.Y]' [lf.chanlocs.X]' [lf.chanlocs.Z]'];

    % Neural features
    GT.feature       = feature;
    GT.trueFrequency = trueFrequency;
    GT.erp           = cfg.erp;
    GT.erp.conditionAmplitude = cfg.erp.conditionAmplitude.*participant.erpGain(:);
    GT.erp.classes   = erpClasses; % checked classes, latency from epoch start
    GT.erp.epochs    = epochs;
    GT.erp.time      = tau;
    GT.erp.waveforms = erpWaveforms; % source x time x condition, before background
    % Scalp polarity and amplitude also depend on the source projections.

    % Mixing matrices
    GT.Araw          = Araw;
    GT.Abrain        = Abrain;
    GT.Aartifact     = Aart;
    GT.brainRank     = rank(double(Abrain));
    GT.mixingRank    = rank(double(A));

    % Artifact information
    GT.badChannels   = badChannels;
    GT.artifactNames = ["EOG","EMG","LineNoise", ...
        "Drift","BadChannel","Movement","Sensor"];
    GT.artifactPower = [ ...
        signalPower(Xeye), ...
        signalPower(Xmus), ...
        signalPower(Xline), ...
        signalPower(Xdrift), ...
        signalPower(Xbad), ...
        signalPower(Xmotion), ...
        signalPower(Xsensor)];
    GT.signalPower   = Psignal;
    GT.noisePower    = Pnoise;

    % Source correlations
    GT.sourceCorrelation = corrcoef(double(S'));

    % Ground-truth ERP and spectral measures
    GT.metrics.source = groundTruthMetrics(S,events,fs,cfg.erp);
    GT.metrics.sensor = groundTruthMetrics(Xclean,events,fs,cfg.erp);

    % Noise information
    GT.noiseLabels = cfg.noiseLabels;
    GT.targetSNR   = cfg.SNR;
    GT.actualSNR   = zeros(size(cfg.SNR));
    GT.noiseScale  = zeros(size(cfg.SNR));

    % 3.11 Save clean reference dataset
    EEG = makeEEG(Xclean,fs,lf.chanlocs,events);
    EEG.setname = sprintf('sub-%02d_Clean',p);
    EEG.etc.participant = p;
    EEG.etc.noiseLevel  = 'Clean';

    pop_saveset(EEG, 'filename',[EEG.setname '.set'], 'filepath',out, 'savemode','twofiles');

    clear EEG

    % 3.12 Generate three contamination levels
    for level = 1:numel(cfg.SNR)
        targetSNR = cfg.SNR(level);

        % Scale artifacts to achieve target SNR
        scale = sqrt(Psignal / (Pnoise*10^(targetSNR/10)));
        X = Xclean+single(scale)*Xnoise;

        actualSNR = 10*log10(Psignal/signalPower(X-Xclean));

        GT.noiseScale(level) = scale;
        GT.actualSNR(level)  = actualSNR;

        GT.scaledArtifactPower(level,:) = scale^2*GT.artifactPower;

        % Create EEGLAB dataset
        EEG = makeEEG(X,fs,lf.chanlocs,events);

        EEG.setname = sprintf('sub-%02d_%s', p,cfg.noiseLabels{level});

        EEG.etc.participant = p;
        EEG.etc.noiseLevel  = cfg.noiseLabels{level};
        EEG.etc.targetSNR   = targetSNR;
        EEG.etc.actualSNR   = actualSNR;

        pop_saveset(EEG, 'filename',[EEG.setname '.set'], 'filepath',out, 'savemode','twofiles');

        fprintf('  %s noise: %.2f dB\n', cfg.noiseLabels{level},actualSNR);

        clear X EEG
    end

    % 3.13 Save ground truth
    save(fullfile(out,'GroundTruth.mat'), 'GT','S','Sart','-v7.3');

    % Save unscaled artifact contributions only when requested.
    if cfg.saveArtifacts
        save(fullfile(out,'Artifacts.mat'), 'Xeye','Xmus','Xline','Xdrift', ...
            'Xbad','Xmotion','Xsensor','-v7.3');
    end

    % 3.14 Clear participant data
    clear S Sart Xclean Xnoise
    clear Xeye Xmus Xline Xdrift
    clear Xbad Xmotion Xsensor

end

fprintf('\nSimulation completed.\n');

%% ========================================================
% LOCAL FUNCTIONS
% =========================================================
%% Generate colored noise

function x = coloredNoise(n,beta)
    w = randn(1,n);
    f = min(0:n-1,n-(0:n-1));
    H = max(f,1).^(-beta/2);
    H(1) = 0;
    x = real(ifft(fft(w).*H));
    x = x-mean(x);
    x = x/std(x);
end

%% Generate intermittent artifact pulses
function x = pulseTrain(n,fs,rate,width)

    x = zeros(1,n);
    nEvents = round(rate*n/fs/60);
    halfWidth = round(4*width*fs);
    tau = (-halfWidth:halfWidth)/fs;
    pulse = exp(-0.5*(tau/width).^2);

    if n<=2*halfWidth+1
        return
    end

    for k = 1:nEvents
        center = randi([halfWidth+1,n-halfWidth]);
        idx = center+(-halfWidth:halfWidth);
        x(idx) = x(idx)+(0.5+rand)*pulse;
    end
end

%% Calculate average signal power
function P = signalPower(X)
    P = 0;
    for k = 1:size(X,1)
        x = double(X(k,:));
        P = P+mean((x-mean(x)).^2);
    end
    P = P/size(X,1);
end

%% Create EEGLAB dataset
function EEG = makeEEG(X,fs,chanlocs,events)
    EEG = eeg_emptyset;

    EEG.data     = X;
    EEG.srate    = fs;
    EEG.nbchan   = size(X,1);
    EEG.pnts     = size(X,2);
    EEG.trials   = 1;
    EEG.xmin     = 0;
    EEG.xmax     = (EEG.pnts-1)/fs;
    EEG.chanlocs = chanlocs;

    for k = 1:height(events)
        EEG.event(k).type = sprintf('Condition_%d',events.Condition(k));
        EEG.event(k).latency  = events.Sample(k);
        EEG.event(k).duration = 0;
    end

    EEG = eeg_checkset(EEG,'eventconsistency');

end

%% Calculate ground-truth metrics
function M = groundTruthMetrics(X,events,fs,erp)
    % Power spectral density
    [P,F] = pwelch(double(X'), 2*fs,fs,2*fs,fs);

    M.PSD  = single(P');
    M.freq = F;

    % Frequency band power
    bands = [1 4; 4 8; 8 13; 13 30; 30 45];
    M.bandNames = ["Delta","Theta","Alpha", "Beta","Gamma"];
    M.bandPower = zeros(size(X,1),size(bands,1));

    for b = 1:size(bands,1)
        idx = F>=bands(b,1) & F<bands(b,2);
        M.bandPower(:,b) = trapz(F(idx),P(idx,:),1)';
    end

    % Extract epochs
    offsets = -round(0.5*fs):round(fs);
    M.time = offsets/fs;

    E = zeros(size(X,1),numel(offsets), height(events),'single');

    for k = 1:height(events)
        E(:,:,k) = X(:,events.Sample(k)+offsets);
    end

    % Baseline correction
    E = E-mean(E(:,offsets<0,:),2);

    % Condition-specific ERPs
    for c = 1:2
        keep = events.Condition==c;
        M.ERP(:,:,c) = mean(E(:,:,keep),3);
    end

    M.ERPcontrast = M.ERP(:,:,1)-M.ERP(:,:,2);

    % Trial-level ERP amplitudes within the configured peak widths.
    idx = abs(1000*M.time-erp.N100.peakLatency)<=erp.N100.peakWidth/2;
    M.N100 = squeeze(mean(E(:,idx,:),2));
    idx = abs(1000*M.time-erp.P100.peakLatency)<=erp.P100.peakWidth/2;
    M.P100 = squeeze(mean(E(:,idx,:),2));

    % Trial-level spectral power
    idx = M.time>=0.15 & M.time<=0.85;
    M.trialBandPower = zeros(size(X,1),size(bands,1),height(events),'single');

    for k = 1:height(events)
        for b = 1:size(bands,1)
            M.trialBandPower(:,b,k) = single(bandpower(double(E(:,idx,k))', fs,bands(b,:))');
        end
    end

    % Condition-specific effect sizes
    A = events.Condition==1;
    B = events.Condition==2;

    M.N100contrast = mean(M.N100(:,A),2) - mean(M.N100(:,B),2);
    M.P100contrast = mean(M.P100(:,A),2) - mean(M.P100(:,B),2);

    M.bandPowerContrast = mean(M.trialBandPower(:,:,A),3) - mean(M.trialBandPower(:,:,B),3);

end

%% Mean-one positive participant gains with a specified coefficient of variation
function gain = positiveGain(cv,count)
    sigma = sqrt(log(1+cv^2));
    gain = exp(sigma*randn(1,count)-sigma^2/2);
end
