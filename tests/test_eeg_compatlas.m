function test_eeg_compatlas
% Dipole labels must be independent of the electrode alignment.
p = fileparts(which('eeglab.m'));
hm = load('-mat', fullfile(p, 'functions', 'supportfiles', 'head_modelColin27_5003_Standard-10-5-Cap339.mat'));
idx = round(linspace(1, 5003, 1000));
vertices = [hm.cortex.vertices(idx, :) ones(numel(idx), 1)];
expected = repmat({'no area'}, 1, numel(idx));
for k = 1:numel(idx)
    area = hm.atlas.colorTable(idx(k));
    if area > 0
        expected{k} = hm.atlas.label{area};
    end
end

% Send the same atlas vertices into each head model and look them up again.
mni = traditionaldipfit([0 -26.604623 -46 0.12346256 0 -1.5707963 1000 1000 1000]);
spherical = traditionaldipfit([-5.658258 1.039259 -42.80596 -0.00981033 0.03362692 0.004391199 860.8199 926.6112 858.162]);
cap385 = [0.832146 -15.6287 2.41142 0.0812144 0.000937391 -1.5732 1.17419 1.06011 1.14846];
standard1005 = [13.4299 0.746361 -0.654923 0.000878113 -0.0818352 0.0023747 0.852832 0.941595 0.85887];
cases = {
    'MNI'       mni       'empty'         []
    'MNI'       mni       'rotation'      [0 0 0 0 0 -pi/2 1 1 1]
    'MNI'       mni       'cap385'        cap385
    'spherical' spherical 'empty'         []
    'spherical' spherical 'identity'      [0 0 0 0 0 0 1 1 1]
    'spherical' spherical 'standard_1005' standard1005
};
matches = zeros(size(cases, 1), 1);
for k = 1:size(cases, 1)
    xyz = vertices * cases{k, 2}';
    EEG = make_eeg(cases{k, 1}, cases{k, 4}, xyz(:, 1:3));
    evalc('EEG = eeg_compatlas(EEG);');
    matches(k) = nnz(strcmp({EEG.dipfit.model.areadk}, expected));
    fprintf('%s %s: %d/%d correct\n', cases{k, 1}, cases{k, 3}, matches(k), numel(idx));
end
assert(all(matches == numel(idx)), 'Atlas vertices did not recover their own labels');

% Fixed MNI positions in mm, starting with component 7 of ORD20_POST_C.
alignment = [0 0 0 -0.08 0 -89.5 1.014 1.014 1.014];
xyz = [4.5305753 23.067517 24.954388; 6 -60 40; -6 -60 40; 58 -20 8; -58 -20 8];
expected = {'caudalanteriorcingulate R', 'precuneus R', 'precuneus L', 'superiortemporal R', 'superiortemporal L'};
EEG = make_eeg('MNI', alignment, xyz);
evalc('EEG = eeg_compatlas(EEG);');
assert(isequal({EEG.dipfit.model.areadk}, expected), 'Unexpected MNI labels');

EEG = make_eeg('CTF', alignment, xyz(1, :));
caught = false;
try
    evalc('EEG = eeg_compatlas(EEG);');
catch err
    caught = strcmp(err.message, 'Unknown coordinate format');
end
assert(caught, 'Expected an error for an unknown coordinate format');

EEG = make_eeg('MNI', alignment, xyz(2, :));
EEG.dipfit.model.posxyz = xyz(2:3, :);
evalc('EEG = eeg_compatlas(EEG);');
assert(~isfield(EEG.dipfit.model, 'areadk') || isempty(EEG.dipfit.model.areadk));
fprintf('MNI anchors, unknown format and bilateral dipole passed\n');
end

function EEG = make_eeg(format, alignment, xyz)
EEG = eeg_emptyset;
EEG.icaweights = eye(size(xyz, 1));
EEG.dipfit.coordformat = format;
EEG.dipfit.coord_transform = alignment;
for k = 1:size(xyz, 1)
    EEG.dipfit.model(k).posxyz = xyz(k, :);
end
end
