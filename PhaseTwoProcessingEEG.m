%% BBAR EEG PIPELINE BENCHMARK
% Stage 2: Modular EEG processing

%% 1. Configuration
addpath(fileparts(mfilename('fullpath'))); % Shared co-registration helper.
cd('E:\BBAR_Pipeline')

cfg = struct();
cfg.project = 'E:\BBAR_Pipeline';
cfg.input = fullfile(cfg.project,'BBAR_SimulatedEEG');
cfg.noiseLabels = {'Low','Medium','High'};
cfg.seed = 20261125;

cfg.load = struct('folder',fullfile(cfg.input,'{participant}'), 'filename','{participant}_{noise}.set');
cfg.zapline = struct('noisefreqs',50,'plotResults',0);
cfg.bandpass = struct('low',0.2,'high',100);
cfg.resample = struct('srate',250);
cfg.locations = struct('file',''); % Empty: use existing Phase One locations
cfg.badchannels = struct('threshold',3,'freqrange',[0.2 100], 'method','spherical');
cfg.rereference = struct('reference',[],'exclude',[],'keepref','on'); % reference: [] = average; 
cfg.gedai = struct('threshold','auto','cycles',12,'lowcut',0.5, 'referenceMatrix','interpolated','parallel',true,'visualize',false, ...
    'epochThreshold',Inf,'channelThreshold',Inf,'smoothing',Inf);
cfg.asr = struct('burstCriterion',20,'maxMem',512,'WindowCriterion', 'off');
cfg.amica = struct('maxIter',2000,'maxThreads',4,'rankTolerance',1e-10);
cfg.iclabel = struct('network','default','brainProbability',0.5, ...
    'classProbability',0.5); % Reporting threshold; removal uses brainProbability.
cfg.canclean = struct('EEG_chans',[],'Noise_chans',[], ...
    'statsWindow',2,'cleanWindow',1,'rhoSqThres_source',0.85, ...
    'filtXtype','no','filtXfreq',[],'filtYtype','Notch','filtYfreq',[3 45], ...
    'rerefX','no','rerefY','no','cleanXwith','X','cleanYwith','no', ...
    'visualizeResults',0,'plotStatsOn',0,'giveCleaningUpdates',0, ...
    'useBoundary',0,'RTBool',0,'calcCCAonWholeData',0,'useExternCalibData',0);
% Empty EEG_chans uses all channels; empty Noise_chans uses those same
% channels as pseudo-references, temporarily band-stopped at 3-45 Hz.
% Boundary handling is off for the uninterrupted Phase One recordings.
% These are starting settings, not tuned benchmark parameters. The reference
% can include genuine slow/high-frequency brain activity; assess preservation.

cfg.epoching = struct('events',{{'Condition_1','Condition_2'}}, 'limits',[-0.3 0.8],'baseline',[]);
% limits are in seconds; baseline is in milliseconds, e.g. [-200 0].
% baseline = [] leaves the epochs without baseline correction.
cfg.autorejection = struct('threshold',100,'probability',5, 'kurtosis',5,'electrodes',[]);
% Reject epochs exceeding any criterion: amplitude +/- threshold (microvolts),
% probability or kurtosis (SD). electrodes = [] uses all channels.
% Set a criterion to Inf to disable it.
cfg.dipfit = bbar_coregistration('settings');
cfg.dipfit.dipplot = 'on';
% HArtMuT simulates the EEG; standard BEM fits both GT and pipeline maps.
% The electrode transform is shared with Phase Three; source positions stay MNI.
cfg.save = struct('folder',fullfile(cfg.project,'BBAR_ProcessedEEG', ...
    '{participant}','{noise}','{pipeline}'), ...
    'filename','{participant}_{noise}_{pipeline}.set', ...
    'savemode','twofiles','nativeAMICA',true);

% Shared continuous input for all method-specific pipelines.
% Derive the path from Standard's Save settings to keep both in sync.
cfg.loadstandard = struct( ...
    'folder',strrep(cfg.save(1).folder,'{pipeline}','Standard'), ...
    'filename',strrep(cfg.save(1).filename,'{pipeline}','Standard'));

% Settings for the second Load/Save in a pipeline (optional).
cfg.load(2) = struct('folder',cfg.save(1).folder, ...
    'filename',cfg.save(1).filename);
cfg.save(2) = cfg.save(1);
cfg.save(2).filename = '{participant}_{noise}_{pipeline}_final.set';

%% 2. Define pipelines

pipelines = {
    'Standard',     {'Load','Bandpass','Resample','Channel Locations','Save'};
    'AMICA',        {'LoadStandard','Rereference','AMICA','ICLabel','Dipfit','Save'};
    % 'GEDAI',        {'LoadStandard','GEDAI','Rereference','Save'};
    % 'GEDAI',        {'LoadStandard','GEDAI','Rereference','Epoching','Autorejection','Save'};
    'GEDAI_AMICA',  {'LoadStandard','GEDAI','Rereference','AMICA','ICLabel','Dipfit','Save'};
    % 'ASR',          {'LoadStandard','ASR','Rereference','Save'};
    'ASR_AMICA',    {'LoadStandard','ASR','Rereference','AMICA','ICLabel','Dipfit','Save'}
    % 'CANCLEAN',     {'LoadStandard','CANCLEAN','Rereference','Save'}
    'CANCLEAN_AMICA',   {'LoadStandard','CANCLEAN','Rereference','AMICA','ICLabel','Dipfit','Save'}
};

modules = struct('load',@loadModule,'loadstandard',@loadStandardModule, ...
    'zapline',@zaplineModule, ...
    'bandpass',@bandpassModule,'resample',@resampleModule, ...
    'locations',@locationsModule,'badchannels',@badChannelsModule, ...
    'rereference',@rereferenceModule, ...
    'gedai',@gedaiModule,'asr',@asrModule,'canclean',@canCleanModule, ...
    'amica',@amicaModule, ...
    'iclabel',@iclabelModule,'epoching',@epochingModule, ...
    'autorejection',@autorejectionModule,'dipfit',@dipfitModule, ...
    'save',@saveModule);

%% 3. Process participants

participants = dir(fullfile(cfg.input,'sub-*'));
participants = participants([participants.isdir]);

for p = 2 %1:numel(participants)
    participant = participants(p).name;
    truth = load(fullfile(cfg.input,participant,'GroundTruth.mat'),'GT');
    cfg.locations.reference = truth.GT.chanlocs;
    registration = bbar_coregistration('settings',truth.GT);
    cfg.dipfit.reference = registration.reference;
    cfg.dipfit.coord_transform = registration.coord_transform;

    for level = 1:numel(cfg.noiseLabels)
        noise = cfg.noiseLabels{level};
        for k = 1:size(pipelines,1)
            name = pipelines{k,1};
            steps = pipelines{k,2};
            EEG = [];
            counts = struct('load',0,'loadstandard',0,'save',0);
            rng(cfg.seed+1000*p+level,'twister');

            fprintf('\nProcessing %s / %s / %s\n',participant,noise,name);

            for step = 1:numel(steps)
                module = lower(strrep(steps{step},' ',''));
                switch module
                    case 'zaplineplus', module = 'zapline';
                    case 'channellocations', module = 'locations';
                    case 're-reference', module = 'rereference';
                    case 'icanclean', module = 'canclean';
                end
                settings = cfg.(module);

                if ismember(module,{'load','loadstandard','save'})
                    counts.(module) = counts.(module)+1;
                    settings = settings(min(counts.(module),numel(settings)));
                    tokens = {'{participant}','{noise}','{pipeline}','{step}'};
                    values = {participant,noise,name,sprintf('%02d',step)};
                    for token = 1:numel(tokens)
                        settings.folder = strrep(settings.folder,tokens{token},values{token});
                        settings.filename = strrep(settings.filename,tokens{token},values{token});
                    end
                end

                if strcmp(module,'save')
                    EEG.etc.pipeline.name = name;
                    EEG.etc.pipeline.modules = steps(1:step);
                    EEG.etc.pipeline.configuration = cfg;
                end

                EEG = modules.(module)(EEG,settings);
            end
        end
    end
end

fprintf('\nProcessing completed.\n');

%% ========================================================
% LOCAL FUNCTIONS
% =========================================================

%% Load
function EEG = loadModule(~,opt)
    EEG = pop_loadset('filename',opt.filename,'filepath',opt.folder);
    % print('Loading dataset.');
end

%% Load shared Standard preprocessing
function EEG = loadStandardModule(~,opt)
    EEG = loadModule([],opt);
    assert(EEG.trials==1,'Standard must be saved before epoching.');
    EEG.etc.pipeline.standardSource = fullfile(opt.folder,opt.filename);
end

%% Zapline-Plus
function EEG = zaplineModule(EEG,opt)
    EEG = clean_data_with_zapline_plus_eeglab_wrapper(EEG,opt);
    % print('Zapline Cleaning.');
end

%% Bandpass filter
function EEG = bandpassModule(EEG,opt)
    EEG = pop_eegfiltnew(EEG,opt.low,opt.high);
    % print('Filtering.');
end

%% Resample
function EEG = resampleModule(EEG,opt)
    EEG = pop_resample(EEG,opt.srate);
    % print('Down-sampling.');
end

%% Channel locations
function EEG = locationsModule(EEG,opt)
    bbar_coregistration('validate',EEG,opt.reference);
    if ~isempty(opt.file)
        locs = readlocs(opt.file);
        candidate = EEG;
        [found,idx] = ismember(lower(string({EEG.chanlocs.labels})), ...
            lower(string({locs.labels})));
        assert(all(found) && numel(unique(idx))==EEG.nbchan, ...
            'Location file must contain every EEG channel exactly once.');
        candidate.chanlocs = locs(idx);
        bbar_coregistration('validate',candidate,opt.reference);
        EEG.chanlocs = candidate.chanlocs;
    end
    % print('Channel Location.');
end

%% Bad channel detection and interpolation
function EEG = badChannelsModule(EEG,opt)
    % Detect each measure on the same data, then interpolate their union.
    methods = {'spec','prob','kurt'};
    bad = struct();

    for k = 1:numel(methods)
        [~,idx] = pop_rejchan(EEG,'elec',1:EEG.nbchan, ...
            'threshold',opt.threshold,'norm','on', ...
            'measure',methods{k},'freqrange',opt.freqrange);
        bad.(methods{k}) = idx(:)';
    end

    bad.indices = unique([bad.spec bad.prob bad.kurt]);
    bad.count = numel(bad.indices);
    bad.labels = {EEG.chanlocs(bad.indices).labels};
    EEG.etc.badChannels = bad;
    EEG.etc.nInterpolatedChannels = bad.count;
    EEG.etc.interpolatedChannels = bad.indices;

    if ~isempty(bad.indices)
        EEG = pop_interp(EEG,bad.indices,opt.method);
    end

    % print('Bad Channels.');
end

%% Re-reference
function EEG = rereferenceModule(EEG,opt)
    EEG = pop_reref(EEG,opt.reference,'exclude',opt.exclude, ...
        'keepref',opt.keepref);
    % print('Re-referincing.');
end

%% GEDAI
function EEG = gedaiModule(EEG,opt)
    EEG = GEDAI(EEG,opt.threshold,opt.cycles,opt.lowcut, ...
        opt.referenceMatrix,opt.parallel,opt.visualize, ...
        opt.epochThreshold,opt.channelThreshold,'eeg',opt.smoothing);
    % print('GEDAI.');
end

%% ASR
function EEG = asrModule(EEG,opt)
    EEG = clean_artifacts(EEG,'FlatlineCriterion','off', ...
        'ChannelCriterion','off','LineNoiseCriterion','off', ...
        'Highpass','off','BurstCriterion',opt.burstCriterion, ...
        'BurstRejection','off','WindowCriterion','off', ...
        'Distance','euclidian','MaxMem',opt.maxMem);
    % print('ASR.');
end

%% iCanClean
function EEG = canCleanModule(EEG,opt)
    assert(exist('pop_iCanClean','file')==2, ...
        'Install iCanClean and add it to the MATLAB path.');
    assert(EEG.trials==1,'Run iCanClean before epoching.');
    if isempty(opt.EEG_chans)
        opt.EEG_chans = 1:EEG.nbchan;
    end
    if isempty(opt.Noise_chans)
        opt.Noise_chans = opt.EEG_chans;
        assert(~strcmpi(opt.filtYtype,'no'), ...
            'Pseudo-references require temporal filtering of the reference signals.');
    end
    assert(opt.cleanWindow>0 && opt.statsWindow>=opt.cleanWindow, ...
        'iCanClean requires 0 < cleanWindow <= statsWindow.');
    assert(all(opt.filtYfreq>0 & opt.filtYfreq<EEG.srate/2), ...
        'Reference filter frequencies must be below Nyquist.');
    args = [fieldnames(opt)';struct2cell(opt)'];
    EEG = pop_iCanClean(EEG,1,args{:});
    % The plugin retains per-window cleaning statistics in EEG.etc.iCanClean.
    assert(~isempty(EEG.etc.iCanClean.numNoiseCompsRemovedPerWindow), ...
        'iCanClean processed no windows; check window and boundary settings.');
    EEG.etc.iCanClean.configuration = opt;
end

%% AMICA
function EEG = amicaModule(EEG,opt)
    X = double(EEG.data);
    mu = mean(X,2);
    X = X-mu;
    eigenvalues = eig((X*X')/size(X,2));
    dataRank = sum(eigenvalues>max(eigenvalues)*opt.rankTolerance);

    % AMICA needs temporary native files even without a Save module.
    % A temporary path avoids spaces in the project's Windows path.
    work = tempname;
    mkdir(work);
    previous = pwd;
    restoreFolder = onCleanup(@() cd(previous));
    cd(work);
    native = fullfile(work,'native');

    [W,S,model] = runamica15(X,'outdir',native,'num_models',1, ...
        'pcakeep',dataRank,'max_iter',opt.maxIter, ...
        'max_threads',opt.maxThreads,'numprocs',1,'do_reject',0);

    EEG.data = X-double(model.data_mean(:));
    if isfield(EEG,'dipfit'), EEG = rmfield(EEG,'dipfit'); end
    if isfield(EEG.etc,'bbarDipfit'), EEG.etc = rmfield(EEG.etc,'bbarDipfit'); end
    EEG.icaweights = W;
    EEG.icasphere = S;
    EEG.icachansind = 1:EEG.nbchan;
    EEG.icawinv = pinv(W*S);
    EEG.icaact = [];
    EEG.etc.amica = struct('rank',dataRank,'weights',W,'sphere',S, ...
        'channels',EEG.icachansind,'removedMean',mu+double(model.data_mean(:)), ...
        'nativeDirectory',native);
    % print('AMICA.');
end

%% ICLabel and component removal
function EEG = iclabelModule(EEG,opt)
    EEG = iclabel(EEG,opt.network);
    labels = EEG.etc.ic_classification.ICLabel;
    brain = strcmpi(labels.classes,'Brain');
    rejected = find(labels.classifications(:,brain)<=opt.brainProbability);
    EEG.etc.iclabel = labels;
    EEG.etc.iclabel.rejected = rejected;
    kept = setdiff(1:size(EEG.icaweights,1),rejected);
    EEG.etc.iclabel.kept = kept;

    % Preserve scores and counts BEFORE removing any components.
    % classifications: original component x class; classes defines column order.
    scores = labels.classifications;
    [probability,classIndex] = max(scores,[],2);
    EEG.etc.iclabel.originalComponent = (1:size(scores,1))';
    EEG.etc.iclabel.predictedClass = reshape(labels.classes(classIndex),[],1);
    EEG.etc.iclabel.predictedProbability = probability;
    EEG.etc.iclabel.classCounts = accumarray(classIndex,1,[numel(labels.classes) 1])';
    EEG.etc.iclabel.classProbability = opt.classProbability;
    EEG.etc.iclabel.thresholdCounts = sum(scores>opt.classProbability,1);
    EEG.etc.iclabel.brainProbability = opt.brainProbability;
    EEG.etc.iclabel.originalCount = size(scores,1);
    EEG.etc.iclabel.keptCount = numel(kept);
    EEG.etc.iclabel.rejectedCount = numel(rejected);
    % classCounts uses the highest score (first class wins ties).
    % thresholdCounts uses score > classProbability, independently per class.
    % kept/rejected and originalComponent refer to the pre-removal ICA indices.

    % Remove non-brain IC contributions; retain any unmodeled PCA residual.
    U = EEG.icaweights*EEG.icasphere;
    A = EEG.icawinv;
    EEG.data = double(EEG.data)-A(:,rejected)*(U(rejected,:)*double(EEG.data));
    % Retain the surviving ICA maps for DIPFIT.
    % Keep fitted model k aligned with surviving ICA map k, even in pipelines
    % that deliberately run DIPFIT before ICLabel.
    if isfield(EEG,'dipfit') && isfield(EEG.dipfit,'model')
        assert(numel(EEG.dipfit.model)==size(EEG.icaweights,1), ...
            'DIPFIT models were already misaligned before IC removal.');
        EEG.dipfit.model = EEG.dipfit.model(kept);
    end
    if isfield(EEG.etc,'bbarDipfit'), EEG.etc = rmfield(EEG.etc,'bbarDipfit'); end
    EEG.icaweights = EEG.icaweights(kept,:);
    EEG.icawinv = A(:,kept);
    EEG.icaact = [];
    EEG.reject.gcompreject = false(1,numel(kept));
    EEG.etc.ic_classification.ICLabel.classifications = labels.classifications(kept,:);
    % print('IClabel.');
end

%% DIPFIT
function EEG = dipfitModule(EEG,opt)
    bbar_coregistration('validate',EEG,opt.reference);
    EEG = bbar_coregistration('fit',EEG,opt);
end

%% Epoching
function EEG = epochingModule(EEG,opt)
    events = cellstr(string(opt.events));
    [EEG,eventIndices] = pop_epoch(EEG,events,opt.limits,'epochinfo','yes');
    if ~isempty(opt.baseline)
        EEG = pop_rmbase(EEG,opt.baseline);
    end
    EEG.etc.epoching = opt;
    EEG.etc.epoching.eventIndices = eventIndices;
    % print('Epoching.');
end

%% Automatic epoch rejection
function EEG = autorejectionModule(EEG,opt)
    electrodes = opt.electrodes;
    if isempty(electrodes)
        electrodes = 1:EEG.nbchan;
    end
    originalCount = EEG.trials;
    EEG = pop_eegthresh(EEG,1,electrodes,-opt.threshold,opt.threshold, ...
        EEG.xmin,EEG.xmax,0,0);
    EEG = pop_jointprob(EEG,1,electrodes,opt.probability,opt.probability,0,0);
    EEG = pop_rejkurt(EEG,1,electrodes,opt.kurtosis,opt.kurtosis,0,0);
    rejected = find(EEG.reject.rejthresh | EEG.reject.rejjp | EEG.reject.rejkurt);
    if ~isempty(rejected)
        EEG = pop_rejepoch(EEG,rejected,0);
    end
    EEG.etc.autorejection = opt;
    EEG.etc.autorejection.rejectedEpochs = rejected;
    EEG.etc.autorejection.count = numel(rejected);
    EEG.etc.autorejection.originalCount = originalCount;
    EEG.etc.autorejection.keptEpochs = setdiff(1:originalCount,rejected);
    % print('Autorejection.');
end

%% Save
function EEG = saveModule(EEG,opt)
    if ~exist(opt.folder,'dir')
        mkdir(opt.folder);
    end

    if opt.nativeAMICA && isfield(EEG.etc,'amica')
        [~,name] = fileparts(opt.filename);
        destination = fullfile(opt.folder,[name '_AMICA']);
        if ~strcmpi(EEG.etc.amica.nativeDirectory,destination)
            copyfile(EEG.etc.amica.nativeDirectory,destination);
        end
        EEG.etc.amica.nativeDirectory = destination;
    end

    [~,EEG.setname] = fileparts(opt.filename);
    EEG = pop_saveset(EEG,'filename',opt.filename, ...
        'filepath',opt.folder,'savemode',opt.savemode);
    % print('Saving.');
end
