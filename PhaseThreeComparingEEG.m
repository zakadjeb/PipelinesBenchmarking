%% BBAR EEG PIPELINE BENCHMARK
% Stage 3: Continuous ICA decomposition comparisons
% Run Configuration, then either analysis section. No epoching or raw EEG loading.

%% Configuration
addpath(fileparts(mfilename('fullpath'))); % Shared registration checks.
cfg = struct();
cfg.project = 'E:\BBAR_Pipeline';
cfg.subject = 'sub-02';
cfg.truth = fullfile(cfg.project,'BBAR_SimulatedEEG',cfg.subject);
cfg.input = fullfile(cfg.project,'BBAR_ProcessedEEG',cfg.subject);
cfg.pipelines = {
    %'P1','Standard';
    'P2','AMICA';
    'P3','GEDAI';
    'P4','GEDAI_AMICA';
    'P5','ASR';
    'P6','ASR_AMICA';
    'P7','CANCLEAN';
    'P8','CANCLEAN_AMICA'};
cfg.conditions = {'GT','Low','Medium','High'};
cfg.datasetSuffix = '.set'; % Use '_final.set' explicitly if that is the intended output.
cfg.expectedICs = 53; % All brain and artifact generators, matched jointly.
cfg.makePlots = true;
cfg.compareDipoles = true; % GT baseline and verified pipeline fits; requires DIPFIT.
% Scalp maps are compared in a common average reference over ICA channels.
% Gain uses W applied to GT in the acquisition reference below. Set this to
% 'native' only if ICA inputs retained the original GT reference.
cfg.gainReference = 'average';
% Spatial cleaning (ASR/GEDAI/etc.) may change the effective forward model.
% Gain/Amari therefore describe recovery relative to the injected model.
set(groot,'defaultFigureVisible','on');

%% 1. Globally optimal IC matching and mixing matrix comparison
% Matching and mixing metrics require neither fitted dipoles nor raw data.
% The optional dipole comparison validates cached fits and refits stale ones.
% Disable cfg.compareDipoles to run only the independent mixing comparison.
amicaPipelines = find(contains(cfg.pipelines(:,2),'AMICA'));
[EEG,GT] = loadDatasets(cfg,amicaPipelines);
[Matches,Comparison] = matchComponents(EEG,GT,cfg,amicaPipelines);
[Mixing,Comparison] = mixingMeasures(Comparison,cfg);
disp(Mixing);
if cfg.makePlots
    plotMixingComparisons(Mixing,cfg,amicaPipelines);
end
if cfg.compareDipoles
    model = bbar_coregistration('settings',GT);
    GTfit = fitGroundTruth(GT,model,cfg);
    DipoleEEG = EEG; % Preserve the decomposition used for matching.
    for p = 1:size(EEG,1)
        for n = 2:size(EEG,2)
            if isempty(EEG{p,n}), continue; end
            % Do not rotate chanlocs, maps or source positions manually.
            % The shared helper applies the electrode transform exactly once.
            name = cfg.pipelines{amicaPipelines(p),2};
            cache = fullfile(cfg.input,cfg.conditions{n},name, ...
                [cfg.subject '_' cfg.conditions{n} '_' name '_DIPFIT.mat']);
            DipoleEEG{p,n} = verifiedDipoleCache(EEG{p,n},model,cache);
        end
    end
    Dipoles = savedDipoleMeasures(DipoleEEG,GT,Matches,cfg,amicaPipelines);
    GTDipoles = groundTruthDipoleMeasures(GTfit,GT,cfg);
    Dipoles = [Dipoles; GTDipoles];
    if cfg.makePlots, plotDipoleComparisons(Dipoles,cfg,amicaPipelines); end
end
% Matches: source-to-IC assignments, including original IC indices.
% Mixing: one summary row per available pipeline/condition.
% Comparison: aligned matrices and gain matrices, indexed like EEG.

%% 2. ICLabel categories before component removal
% Read original classifications before component removal; no epochs required.
icPipelines = find(contains(cfg.pipelines(:,2),'AMICA'));
[labelData,GT] = loadDatasets(cfg,icPipelines);
GTGeneratorCounts = generatorCounts(GT);
ICLabels = table();
for p = 1:size(labelData,1)
    for n = 2:numel(cfg.conditions)
        E = labelData{p,n};
        if isempty(E) || ~isfield(E.etc,'iclabel'), continue; end
        labels = E.etc.iclabel;
        [~,category] = max(labels.classifications,[],2);
        counts = accumarray(category,1,[numel(labels.classes) 1]);
        rows = table(repmat(string(cfg.pipelines{icPipelines(p),2}),numel(counts),1), ...
            repmat(string(cfg.conditions{n}),numel(counts),1), ...
            string(labels.classes(:)),counts, ...
            'VariableNames',{'Pipeline','Noise','Class','Count'});
        ICLabels = [ICLabels; rows];
    end
end

if ~isempty(ICLabels)

    names = string(cfg.pipelines(icPipelines,2));
    % classes = unique(ICLabels.Class,'stable');
    classes = ["Brain";"Muscle";"Eye";"Other"];

    % Colormap
    cmap = slanCM("pride",numel(cfg.conditions));
    cmap = interp1(1:size(cmap,1),cmap, ...
        linspace(1,size(cmap,1),numel(names)+1));

    % Set GT colour to grey
    cmap(1,:) = [0.45 0.45 0.45];

    figure('Name','ICLabel categories before removal', 'Position',[75 75 800 300],'Color',[1 1 1]);

    tiledlayout(1,numel(cfg.conditions)-1,'TileSpacing','compact','Padding','tight');

    for n = 2:numel(cfg.conditions)

        nexttile; hold on;

        rows = ICLabels(ICLabels.Noise==cfg.conditions{n},:);
        values = nan(numel(classes),numel(names)+1);

        % Ground truth generator counts
        for c = 1:numel(classes)
            keep = strcmpi(string(GTGeneratorCounts.Class),classes(c));
            if any(keep)
                values(c,1) = sum(GTGeneratorCounts.Count(keep));
            end
        end

        % Pipeline ICLabel counts
        for p = 1:numel(names)
            for c = 1:numel(classes)

                keep = rows.Pipeline==names(p) & ...
                    rows.Class==classes(c);

                if any(keep)
                    values(c,p+1) = rows.Count(keep);
                end

            end
        end

        % Grouped bar plot
        b = bar(values,'grouped');

        for p = 1:numel(b)
            b(p).FaceColor = cmap(p,:);
            b(p).EdgeColor = 'none';
        end

        xticks(1:numel(classes));
        xticklabels(classes);
        xtickangle(35);

        ylabel('# ICs');
        title([cfg.conditions{n} ' noise level']);
        grid on;

        legend(["Ground Truth"; names(:)], ...
            'Interpreter','none','Location','best');

    end

    % Equal y-axis limits across all three tiles
    linkaxes(findall(gcf,'Type','axes'),'y');

    % sgtitle('ICLabel categories before component removal');

end
% One category per original IC (first class wins exact ties). Missing scores
% are not treated as zero. GT and non-ICA pipelines have no classifications.

%% Local functions
function [data,GT] = loadDatasets(cfg,pipelines)

    item = load(fullfile(cfg.truth,'GroundTruth.mat'),'GT');
    GT = item.GT;

    % Current simulation coordinates are authoritative, never cached coordinates.
    truth = struct();
    truth.nbchan = numel(GT.chanlocs);
    truth.chanlocs = GT.chanlocs;
    truth.srate = GT.fs;
    truth.trials = 1;
    truth.pnts = 2;
    truth.data = zeros(truth.nbchan,2);
    truth.xmin = 0;
    truth.xmax = 1/truth.srate;
    truth.times = [0 1000/truth.srate];

    data = cell(numel(pipelines),numel(cfg.conditions));

    for p = 1:numel(pipelines)

        truth.group = cfg.pipelines{pipelines(p),1};
        truth.condition = 'GT';
        truth.subject = cfg.subject;
        data{p,1} = truth;

        for n = 2:numel(cfg.conditions)

            E = loadICAResult(cfg,cfg.pipelines{pipelines(p),2}, ...
                cfg.conditions{n});

            if isempty(E), continue; end

            E.group = truth.group;
            E.condition = cfg.conditions{n};
            E.subject = cfg.subject;
            data{p,n} = E;

        end
    end
end

function E = loadICAResult(cfg,name,noise)
    folder = fullfile(cfg.input,noise,name);
    file = fullfile(folder,[cfg.subject '_' noise '_' name cfg.datasetSuffix]);
    E = [];
    if ~exist(file,'file')
        warning('Missing ICA output: %s. Skipping.',file);
        return;
    end
    % EEGLAB .set files are MAT files, either top-level fields or an EEG struct.
    % Read metadata and decomposition only; do not load external .fdt samples.
    item = load(file,'-mat');
    if isfield(item,'EEG'), item = item.EEG; end
    if item.trials~=1
        warning('Skipping older epoched output: %s. Rerun Phase Two for this dataset.',file);
        return;
    end
    if ~isfield(item,'icaweights') || ~isfield(item,'icawinv')
        warning('No saved ICA decomposition in %s. Skipping.',file);
        return;
    end
    E = item;
    E.data = []; E.icaact = []; % Analysis uses maps and saved labels only.
end

function T = generatorCounts(GT)
    % Count anatomical generators, not events, signal power, or recoverable ICs.
    atlas = string(GT.sourceAtlas(:));
    nBrain = size(GT.Abrain,2);
    artifactAtlas = atlas(nBrain+1:end);
    classes = ["Brain";"Muscle";"Eye"];
    counts = [nBrain;sum(contains(artifactAtlas,'Muscle','IgnoreCase',true)); ...
        sum(contains(artifactAtlas,'EyeCornea','IgnoreCase',true))];
    T = table(classes,counts,'VariableNames',{'Class','Count'});
    % Line noise, sensor noise, drift and motion are added at sensor level;
    % they have no one-to-one ground-truth IC counts in this simulation.
end

function [Matches,C] = matchComponents(data,GT,cfg,pipelines)
    Matches = table(); C = cell(size(data));
    % These are the actual normalized projections used in Phase One:
    % Xclean = GT.Abrain*S; physiological artifacts = GT.Aartifact*Sart.
    % Noise-level gain is absorbed into artifact time courses (scale*Sart).
    Aall = double([GT.Abrain GT.Aartifact]);
    N = cfg.expectedICs;
    assert(size(Aall,2)==N,'Expected exactly %d ground-truth sources.',N);
    gtLabels = lower(strtrim(string({GT.chanlocs.labels})));
    assert(numel(unique(gtLabels))==numel(gtLabels),'Duplicate GT channel labels.');
    assert(size(Aall,1)==numel(gtLabels),'GT maps and channel labels disagree.');
    for p = 1:size(data,1)
        for n = 2:size(data,2)
            E = data{p,n};
            if isempty(E), continue; end
            bbar_coregistration('validate',E,GT.chanlocs);
            B = double(E.icawinv);
            W = double(E.icaweights)*double(E.icasphere);
            channels = E.icachansind;
            assert(all(channels>=1 & channels<=numel(E.chanlocs)) && ...
                all(channels==fix(channels)) && numel(unique(channels))==numel(channels), ...
                'Invalid or duplicate ICA channel indices.');
            labels = lower(strtrim(string({E.chanlocs(channels).labels})));
            [found,order] = ismember(labels,gtLabels);
            assert(all(found) && numel(unique(labels))==numel(labels), ...
                'ICA channel labels must uniquely match the GT montage.');
            assert(size(B,2)==N && size(W,1)==N, ...
                'Expected exactly %d ICs; use the decomposition before removal.',N);
            assert(size(B,1)==numel(order) && size(W,2)==numel(order), ...
                'ICA matrices do not agree with icachansind.');
            Araw = Aall(order,:);
            assert(all(isfinite(Araw(:))) && all(isfinite(B(:))) && ...
                all(isfinite(W(:))),'Nonfinite ICA or ground-truth matrices.');
            % Common average reference removes the arbitrary channel offset.
            A = Araw-mean(Araw,1); B = B-mean(B,1);
            na = vecnorm(A); nb = vecnorm(B);
            assert(all(na>0) && all(nb>0), ...
                'Constant scalp maps have undefined Pearson correlations.');
            R = (A./na)'*(B./nb); R = max(-1,min(1,R));
            % Rows are GT sources, columns are current IC indices.
            component = optimalAssignment(1-abs(R));
            source = (1:N)';
            signedR = R(sub2ind([N N],source,component));
            original = (1:N)';
            if isfield(E,'etc') && isfield(E.etc,'iclabel') && ...
                    isfield(E.etc.iclabel,'kept')
                original = E.etc.iclabel.kept(:);
                assert(numel(original)==N && all(isfinite(original)) && ...
                    all(original>=1 & original==fix(original)) && ...
                    numel(unique(original))==N,'Invalid original IC index mapping.');
            end
            rows = table(repmat(string(cfg.pipelines{pipelines(p),2}),N,1), ...
                repmat(string(cfg.conditions{n}),N,1),repmat(string(cfg.subject),N,1), ...
                source,component,original(component),source<=size(GT.Abrain,2), ...
                signedR,abs(signedR),'VariableNames',{'Pipeline','Condition', ...
                'Subject','MatchedSource','Component','OriginalComponent','Brain', ...
                'SignedCorrelation','MapCorrelation'});
            Matches = [Matches; rows]; %#ok<AGROW>
            C{p,n} = struct('TrueMixing',A,'EstimatedMixing',B(:,component), ...
                'RawTrueMixing',Araw,'Unmixing',W(component,:), ...
                'Correlation',abs(R(:,component)),'Component',component, ...
                'ChannelLabels',labels,'Pipeline',rows.Pipeline(1), ...
                'Condition',rows.Condition(1));
        end
    end
end

function component = optimalAssignment(cost)
    % Hungarian shortest augmenting path algorithm, O(N^3), no toolbox.
    % Complete assignment minimizes total cost, not a greedy sequence.
    N = size(cost,1);
    assert(isequal(size(cost),[N N]) && all(isfinite(cost(:))), ...
        'Assignment requires a finite square cost matrix.');
    u = zeros(N,1); v = zeros(N+1,1); owner = zeros(N+1,1);
    way = zeros(N+1,1);
    for i = 1:N
        owner(1) = i; j0 = 1;
        minv = inf(N+1,1); used = false(N+1,1);
        while true
            used(j0) = true; i0 = owner(j0); delta = inf; j1 = 0;
            for j = 2:N+1
                if used(j), continue; end
                cur = cost(i0,j-1)-u(i0)-v(j);
                if cur<minv(j), minv(j)=cur; way(j)=j0; end
                if minv(j)<delta, delta=minv(j); j1=j; end
            end
            for j = 1:N+1
                if used(j)
                    u(owner(j)) = u(owner(j))+delta;
                    v(j) = v(j)-delta;
                else
                    minv(j) = minv(j)-delta;
                end
            end
            j0 = j1;
            if owner(j0)==0, break; end
        end
        while true
            j1 = way(j0); owner(j0) = owner(j1); j0 = j1;
            if j0==1, break; end
        end
    end
    component = zeros(N,1);
    for j = 2:N+1, component(owner(j))=j-1; end
end

function [Mixing,C] = mixingMeasures(C,cfg)
    Mixing = table();
    for k = 1:numel(C)
        D = C{k}; if isempty(D), continue; end
        A = D.TrueMixing; B = D.EstimatedMixing;
        % Least-squares scalar per matched column resolves sign AND scale.
        scale = sum(A.*B,1)./sum(B.^2,1);
        D.Scale = scale; D.AlignedMixing = B.*scale;
        frobenius = norm(A-D.AlignedMixing,'fro')/norm(A,'fro');
        switch lower(cfg.gainReference)
            case 'average', again = A;
            case 'native', again = D.RawTrueMixing;
            otherwise, error('gainReference must be average or native.');
        end
        D.Gain = D.Unmixing*again;
        H = abs(D.Gain); N = size(H,1);
        rowMax = max(H,[],2); colMax = max(H,[],1);
        if any(rowMax==0) || any(colMax==0)
            amari = NaN; % Degenerate separation, not a perfect result.
        else
            amari = (sum(sum(H,2)./rowMax-1)+ ...
                sum(sum(H,1)./colMax-1))/(2*N*(N-1));
        end
        % Display normalization only: unit row maxima avoids zero diagonals.
        D.NormalizedGain = H./max(rowMax,realmin);
        D.GroundTruthRank = rank(again);
        if D.GroundTruthRank<N
            warning('Ground truth has rank %d < %d for %s / %s; exact recovery is impossible.', ...
                D.GroundTruthRank,N,D.Pipeline,D.Condition);
        end
        rows = table(D.Pipeline,D.Condition,mean(diag(D.Correlation)), ...
            frobenius,amari,D.GroundTruthRank,'VariableNames', ...
            {'Pipeline','Condition','MeanMapCorrelation','NormalizedFrobenius', ...
            'AmariIndex','GroundTruthRank'});
        Mixing = [Mixing; rows]; %#ok<AGROW>
        C{k} = D;
    end
    % Amari is computed on |W*A| in the stated source units. It is zero for
    % a scaled permutation, but nonzero values depend on source scaling.
end

function plotMixingComparisons(Mixing,cfg,pipelines)
    % Each cell contains dataset-level observations for one pipeline.
    % Single datasets show points; distributions require repeated datasets.
    names = string(cfg.pipelines(pipelines,2));
    conditions = {'Low','Medium','High'};
    colors = pipelineColors(numel(names));
    fields = {'AmariIndex','NormalizedFrobenius','MeanMapCorrelation'};
    labels = {'Amari index','Normalized Frobenius error','Mean map correlation'};
    figure('Name','Mixing matrix comparison','Color','w','Position',[50 50 500 500]);
    layout = tiledlayout(3,3,'TileSpacing','compact','Padding','compact');
    axesGrid = gobjects(3,3);
    for row = 1:3
        for col = 1:3
            ax = nexttile(layout); axesGrid(row,col) = ax;
            values = cell(1,numel(names));
            for p = 1:numel(names)
                if isempty(Mixing), continue; end
                keep = Mixing.Pipeline==names(p) & Mixing.Condition==conditions{col};
                x = Mixing.(fields{row})(keep);
                values{p} = x(isfinite(x));
                values{p} = values{p}(:);
            end
            counts = cellfun(@numel,values);
            if any(counts)
                % Density estimation needs variation in every group. Keep
                % missing pipeline slots instead of shifting their labels.
                density = all(cellfun(@(x) numel(x)>1 && std(x)>1e-12,values));
                % Two rows avoid the helper's singleton jitter edge case.
                % NaN padding adds no observations and preserves all values.
                maxN = max(2,max(counts));
                for p = 1:numel(values)
                    values{p}(end+1:maxN,1) = NaN;
                end
                bbar_raincloud(values,'nexttile',ax,'cmap',colors, ...
                    'BoxPlot',double(any(counts>1)),'Scatter',1, ...
                    'Normal',double(density),'BarPlot',0, ...
                    'ScatterSize',25,'alpha',0.5,'jitterAmount',0.1, ...
                    'BoxWidth',0.25,'showMean',1,'showMedian',1, ...
                    'writeXTicks',0,'ylabel',labels{row}, ...
                    'title',[conditions{col} ' noise'],'grid','on','ylim',[0 1]);
            end
            formatComparisonAxes(ax,names,labels{row},conditions{col});
            if ~any(counts)
                text(ax,0.5,0.5,'No data','Units','normalized','HorizontalAlignment','center');
            end
        end
        linkaxes(axesGrid(row,:),'y');
        if row==3, ylim(axesGrid(row,1),[0 1]); end
    end
end

function T = savedDipoleMeasures(data,GT,Matches,cfg,pipelines)
    % Use the globally matched IC indices; never rematch by dipole proximity.
    % As before, anatomical distances and RV are reported for brain-matched
    % ICs. Artifact generators do not have a comparable single brain dipole.
    T = table();
    nBrain = size(GT.Abrain,2);
    assert(size(GT.sourcePos,1)>=nBrain && size(GT.sourcePos,2)==3, ...
        'GT.sourcePos must contain injected brain positions in MNI millimetres.');
    for p = 1:size(data,1)
        for n = 2:size(data,2)
            E = data{p,n};
            if isempty(E) || isempty(Matches), continue; end
            keep = Matches.Pipeline==string(cfg.pipelines{pipelines(p),2}) & ...
                Matches.Condition==string(cfg.conditions{n}) & Matches.Brain;
            rows = Matches(keep,:);
            rows.DistanceToTrueMM = nan(height(rows),1);
            rows.RV = nan(height(rows),1);
            if ~isfield(E,'dipfit') || ~isfield(E.dipfit,'model') || ...
                    isempty(E.dipfit.model)
                warning('No saved dipole fits for %s / %s; dipole values remain missing.', ...
                    cfg.pipelines{pipelines(p),2},cfg.conditions{n});
            else
                models = E.dipfit.model;
                assert(numel(models)==size(E.icawinv,2), ...
                    'Saved dipole models must correspond to current IC indices.');
                if isfield(E.dipfit,'coordformat') && ~isempty(E.dipfit.coordformat)
                    assert(strcmpi(E.dipfit.coordformat,'MNI'), ...
                        'Saved dipole coordinates must be MNI to compare with GT.sourcePos.');
                end
                for k = 1:height(rows)
                    model = models(rows.Component(k));
                    if isfield(model,'rv') && isscalar(model.rv) && isfinite(model.rv)
                        rows.RV(k) = double(model.rv);
                    end
                    if isfield(model,'posxyz') && isequal(size(model.posxyz),[1 3]) && ...
                            all(isfinite(model.posxyz))
                        target = double(GT.sourcePos(rows.MatchedSource(k),:));
                        rows.DistanceToTrueMM(k) = norm(double(model.posxyz)-target);
                    end
                end
            end
            T = [T; rows]; %#ok<AGROW>
        end
    end
end

function plotDipoleComparisons(Dipoles,cfg,pipelines)
    names = ["GT fit"; string(cfg.pipelines(pipelines,2))];
    conditions = {'Low','Medium','High'};
    colors = [0.45 0.45 0.45; pipelineColors(numel(names)-1)];
    fields = {'DistanceToTrueMM','RV'};
    labels = {'Distance to injected source (mm)','Residual variance (fraction)'};
    figure('Name','Dipole comparison: brain-matched ICs','Color','w', ...
        'Position',[75 75 500 500]);
    layout = tiledlayout(2,3,'TileSpacing','compact','Padding','compact');
    axesGrid = gobjects(2,3);
    for row = 1:2
        for col = 1:3
            ax = nexttile(layout); axesGrid(row,col) = ax; hold(ax,'on');
            values = cell(1,numel(names));
            for p = 1:numel(names)
                if isempty(Dipoles), continue; end
                if p==1
                    keep = Dipoles.Pipeline=="GT fit" & Dipoles.Condition=="GT";
                else
                    keep = Dipoles.Pipeline==names(p) & Dipoles.Condition==conditions{col};
                end
                x = Dipoles.(fields{row})(keep);
                values{p} = x(isfinite(x));
            end
            % Preserve the established raincloud style when every group has
            % enough spread for density estimation. Otherwise show points
            % and means without hiding or shifting missing pipeline slots.
            canRaincloud = exist('bbar_raincloud','file') && exist('ksdensity','file') && ...
                numel(names)>1 && all(cellfun(@(x) numel(x)>1 && std(x)>1e-12,values));
            if canRaincloud
                maxN = max(cellfun(@numel,values));
                for p = 1:numel(values), values{p}(end+1:maxN,1) = NaN; end
                bbar_raincloud(values,'nexttile',ax,'cmap',colors,'BoxPlot',1, ...
                    'Scatter',1,'Normal',0,'BarPlot',0,'ScatterSize',15, ...
                    'alpha',0.5,'jitterAmount',0.1,'BoxWidth',0.25, ...
                    'showMean',1,'showMedian',1,'writeXTicks',0, ...
                    'ylabel',labels{row},'title',conditions{col},'grid','on');
            else
                for p = 1:numel(names)
                    x = values{p}; if isempty(x), continue; end
                    scatter(ax,p+linspace(-0.1,0.1,numel(x))',x,15,colors(p,:),'filled');
                    plot(ax,[p-0.18 p+0.18],mean(x)*[1 1],'-','Color',colors(p,:),'LineWidth',2);
                end
            end
            formatComparisonAxes(ax,names,labels{row},conditions{col});
            if all(cellfun(@isempty,values))
                text(ax,0.5,0.5,'No saved valid fits','Units','normalized', ...
                    'HorizontalAlignment','center');
            end
        end
        linkaxes(axesGrid(row,:),'y');
    end
end

function colors = pipelineColors(count)
    colors = lines(count);
    if count>1 && exist('slanCM','file'), colors = slanCM('pride',count); end
end

function formatComparisonAxes(ax,names,label,condition)
    xticks(ax,1:numel(names)); xticklabels(ax,names); xtickangle(ax,25);
    set(ax,'TickLabelInterpreter','none','Color','w','XColor','k','YColor','k');
    xlim(ax,[0.5 numel(names)+0.5]);
    ylabel(ax,label,'Color','k'); title(ax,[condition ' noise'],'Color','k'); grid(ax,'on');
end

function E = fitGroundTruth(GT,model,cfg)
    % Fit the known clean maps with the SAME model/reference as pipeline ICs.
    E = eeg_emptyset;
    E.nbchan = numel(GT.chanlocs); E.chanlocs = GT.chanlocs; E.srate = GT.fs;
    E.trials = 1; E.pnts = 2; E.data = zeros(E.nbchan,2);
    E.xmin = 0; E.xmax = 1/E.srate; E.times = [0 1000/E.srate];
    A = double(GT.Abrain); A = A-mean(A,1);
    E.icawinv = A; E.icaweights = pinv(A); E.icasphere = eye(E.nbchan);
    E.icachansind = 1:E.nbchan; E.icaact = []; E.ref = 'averef';
    cache = fullfile(cfg.truth,'GT_DIPFIT.mat');
    legacy = fullfile(cfg.truth,'GT_DIPFIT.set');
    item = struct();
    if isfile(cache)
        item = load(cache,'dipfit','bbarDipfit');
    elseif isfile(legacy)
        old = load(legacy,'-mat');
        if isfield(old,'EEG'), old = old.EEG; end
        if isfield(old,'dipfit'), item.dipfit = old.dipfit; end
        if isfield(old,'etc') && isfield(old.etc,'bbarDipfit')
            item.bbarDipfit = old.etc.bbarDipfit;
        end
    end
    if isfield(item,'dipfit'), E.dipfit = item.dipfit; end
    if isfield(item,'bbarDipfit'), E.etc.bbarDipfit = item.bbarDipfit; end
    % Always validate provenance, even if a cached model has the right count.
    E = bbar_coregistration('ensure',E,model);
    dipfit = E.dipfit; bbarDipfit = E.etc.bbarDipfit;
    if ~isfile(cache) || ~isequaln(item,struct('dipfit',dipfit,'bbarDipfit',bbarDipfit))
        save(cache,'dipfit','bbarDipfit');
    end
end

function T = groundTruthDipoleMeasures(E,GT,cfg)
    N = size(GT.Abrain,2); source = (1:N)';
    matches = table(repmat("GT fit",N,1),repmat("GT",N,1), ...
        repmat(string(cfg.subject),N,1),source,source,source,true(N,1), ...
        ones(N,1),ones(N,1),'VariableNames',{'Pipeline','Condition', ...
        'Subject','MatchedSource','Component','OriginalComponent','Brain', ...
        'SignedCorrelation','MapCorrelation'});
    local = cfg; local.pipelines = {'GT','GT fit'}; local.conditions = {'GT','GT'};
    T = savedDipoleMeasures({[],E},GT,matches,local,1);
end

function E = verifiedDipoleCache(E,model,cache)
    % Separate metadata cache: do not rewrite the processed EEG dataset.
    item = struct();
    if isfile(cache)
        item = load(cache,'dipfit','bbarDipfit');
        if isfield(item,'dipfit'), E.dipfit = item.dipfit; end
        if isfield(item,'bbarDipfit'), E.etc.bbarDipfit = item.bbarDipfit; end
    end
    E = bbar_coregistration('ensure',E,model);
    dipfit = E.dipfit; bbarDipfit = E.etc.bbarDipfit;
    if ~isfile(cache) || ~isequaln(item,struct('dipfit',dipfit,'bbarDipfit',bbarDipfit))
        save(cache,'dipfit','bbarDipfit');
    end
end
