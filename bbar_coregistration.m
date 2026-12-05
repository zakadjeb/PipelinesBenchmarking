function out = bbar_coregistration(action,varargin)
% Shared HArtMuT/SEREEGA -> standard DIPFIT BEM registration.
% SEREEGA electrodes: X=anterior, Y=left, Z=superior.
% HArtMuT source positions and DIPFIT results: MNI millimetres.
% The -pi/2 electrode rotation must NOT be applied to source positions.
switch action
    case 'settings'
        folder = fullfile(fileparts(which('pop_dipfit_settings')),'standard_BEM');
        out = struct('hdmfile',fullfile(folder,'standard_vol.mat'), ...
            'mrifile',fullfile(folder,'standard_mri.mat'), ...
            'chanfile',fullfile(folder,'elec','standard_1005.elc'), ...
            'coordformat','MNI','coord_transform',[0 0 0 0 0 -pi/2 1 1 1], ...
            'chansel',[],'components',[],'threshold',100, ...
            'dipplot','off','plotopt',{{'normlen','on'}});
        if ~isempty(varargin)
            GT = varargin{1};
            if isfield(GT,'coordinates')
                c = GT.coordinates;
                assert(strcmpi(c.sourceFrame,'MNI') && strcmpi(c.sourceUnit,'mm'), ...
                    'GT source coordinates must be MNI millimetres.');
                assert(isequal(c.electrodeToMNI,out.coord_transform), ...
                    'GT electrode transform disagrees with the SEREEGA axis convention.');
            else
                warning('Legacy GT lacks coordinate metadata; using the verified SEREEGA convention.');
            end
            out.reference = GT.chanlocs;
            if isfield(GT,'electrodePosMNI')
                xyz = coordinates(GT.chanlocs);
                assert(isequal(size(GT.electrodePosMNI),size(xyz)) && ...
                    max(abs([-xyz(:,2) xyz(:,1) xyz(:,3)]-GT.electrodePosMNI),[],'all')<1e-6, ...
                    'GT electrode coordinates no longer agree with saved MNI positions.');
            end
        end
    case 'validate'
        E = varargin{1}; reference = varargin{2};
        labels = lower(string({E.chanlocs.labels}));
        truthLabels = lower(string({reference.labels}));
        assert(numel(unique(labels))==numel(labels) && ...
            numel(unique(truthLabels))==numel(truthLabels), ...
            'Channel labels must be unique.');
        [found,order] = ismember(labels,truthLabels);
        assert(numel(labels)==numel(truthLabels) && all(found), ...
            'Dataset and Phase One must contain the same channels.');
        xyz = coordinates(E.chanlocs); expected = coordinates(reference(order));
        assert(isequal(size(xyz),size(expected)) && ...
            all(abs(xyz-expected)<1e-6,'all'), ...
            ['Channel coordinates differ from Phase One. Recreate Standard ' ...
             'with the original HArtMuT channel locations before fitting.']);
        out = order;
    case {'fit','ensure'}
        E = varargin{1}; opt = varargin{2};
        if isfield(opt,'reference')
            bbar_coregistration('validate',E,opt.reference);
        end
        if isempty(E.icaweights)
            if isfield(E,'dipfit'), E = rmfield(E,'dipfit'); end
            E.etc.dipfit.skipped = 'No retained ICA components';
            out = E; return;
        end
        expected = signature(E,opt);
        valid = isfield(E.etc,'bbarDipfit') && ...
            isequaln(E.etc.bbarDipfit,expected) && ...
            isfield(E,'dipfit') && isfield(E.dipfit,'model') && ...
            numel(E.dipfit.model)==size(E.icaweights,1) && ...
            sameSettings(E.dipfit,expected.settings);
        if strcmp(action,'ensure') && valid, out = E; return; end
        if strcmp(action,'ensure')
            fprintf('Refitting DIPFIT: missing or stale registration/map provenance.\n');
        end
        % Fit scalp maps in a two-sample container. FieldTrip may request ICA
        % activations even though localization uses only spatial topographies.
        % This also supports Phase Three metadata with no external .fdt loaded.
        F = E;
        F.data = zeros(E.nbchan,2);
        F.icaact = zeros(size(E.icaweights,1),2);
        F.trials = 1; F.pnts = 2; F.xmin = 0;
        F.xmax = 1/E.srate; F.times = [0 1000/E.srate];
        F.event = []; F.urevent = []; F.epoch = [];
        % Clear previous starting positions as well as previous final fits.
        F.dipfit = struct();
        s = expected.settings;
        F = pop_dipfit_settings(F,'hdmfile',s.hdmfile, ...
            'mrifile',s.mrifile,'chanfile',s.chanfile, ...
            'coordformat',s.coordformat,'coord_transform',s.coord_transform, ...
            'chansel',s.chansel);
        F = pop_multifit(F,s.components,'threshold',s.threshold, ...
            'dipplot',opt.dipplot,'plotopt',opt.plotopt);
        assert(isfield(F.dipfit,'model') && ...
            numel(F.dipfit.model)==size(E.icaweights,1), ...
            'DIPFIT returned a model count inconsistent with the ICA maps.');
        fitted = arrayfun(@(m) isscalar(m.rv) && isfinite(m.rv) && ...
            isequal(size(m.posxyz),[1 3]) && all(isfinite(m.posxyz)), ...
            F.dipfit.model);
        assert(any(fitted), ['DIPFIT returned no valid fits. Check the MATLAB/' ...
            'FieldTrip errors above. No fit provenance was saved.']);
        E.dipfit = F.dipfit;
        E.etc.bbarDipfit = expected;
        out = E;
    otherwise
        error('Unknown co-registration action: %s',action);
end
end

function value = signature(E,opt)
channels = opt.chansel;
if isempty(channels), channels = E.icachansind; end
components = opt.components;
if isempty(components), components = 1:size(E.icaweights,1); end
assert(all(ismember(channels,E.icachansind)), ...
    'DIPFIT channels must belong to the ICA decomposition.');
s = struct('hdmfile',opt.hdmfile,'mrifile',opt.mrifile, ...
    'chanfile',opt.chanfile,'coordformat',opt.coordformat, ...
    'coord_transform',opt.coord_transform,'chansel',channels(:)', ...
    'components',components(:)','threshold',opt.threshold);
% Also invalidate fits after changing DIPFIT/FieldTrip implementations.
files = {s.hdmfile,s.mrifile,s.chanfile,which('pop_dipfit_settings'), ...
    which('pop_multifit'),which('eeglab2fieldtrip'),which('ft_dipolefitting'), ...
    which('traditionaldipfit'),which('bbar_coregistration')};
fileInfo = cell(size(files));
for k = 1:numel(files)
    info = dir(files{k});
    assert(isscalar(info),'DIPFIT model file is missing: %s',files{k});
    fileInfo{k} = struct('path',files{k},'bytes',info.bytes,'datenum',info.datenum);
end
value = struct('version',1,'settings',s,'modelFiles',{fileInfo}, ...
    'labels',{reshape({E.chanlocs.labels},1,[])}, ...
    'xyz',coordinates(E.chanlocs),'icaChannels',E.icachansind(:)', ...
    'maps',double(E.icawinv));
end

function yes = sameSettings(model,s)
fields = {'hdmfile','mrifile','chanfile','coordformat','coord_transform','chansel'};
yes = true;
for k = 1:numel(fields)
    name = fields{k};
    yes = yes && isfield(model,name) && isequaln(model.(name),s.(name));
end
end

function xyz = coordinates(locs)
assert(all(isfield(locs,{'X','Y','Z'})), 'Missing Cartesian channel coordinates.');
xyz = [[locs.X]' [locs.Y]' [locs.Z]'];
assert(isequal(size(xyz),[numel(locs) 3]) && all(isfinite(xyz),'all'), ...
    'Every channel must have finite scalar X/Y/Z coordinates.');
end
