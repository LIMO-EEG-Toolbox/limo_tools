function tests = test_regression_null_shared
% Second level regression (only continuous regressors): the null data of
% draw B must use the same rows of the shared boot_table in every channel,
% and limo_contrast must replay the same draws (issue #249).
%
%   results = runtests('tests/test_regression_null_shared.m')
%
% Runs limo_random_robust(4,...) on two identical channels (5 frames, 20
% subjects, 800 bootstraps). Requires the LIMO toolbox on the path.
% ------------------------------
%  Copyright (C) LIMO Team 2026

tests = functiontests(localfunctions);
end

function setupOnce(testCase)
here = fileparts(fileparts(mfilename('fullpath')));
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(here));
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(here,'limo_cluster_functions')));
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(here,'external')));
testCase.TestData.origdir = pwd;
testCase.TestData.random  = rng;
d = tempname; mkdir(d);
rng(1);
Yr = repmat(randn(1,5,20), [2 1 1]);       % 2 identical channels, 5 frames, 20 subjects
x  = (1:20)';
LIMO = struct('dir', d, 'Level', 2, 'Analysis', 'Time', 'Type', 'Channels');
LIMO.data.chanlocs = struct('labels', {'Ch1','Ch2'});
LIMO.data.neighbouring_matrix = [0 1; 1 0];
LIMO.data.start = 0; LIMO.data.end = 4; LIMO.data.sampling_rate = 1;
LIMO.design = struct('bootstrap', 800, 'tfce', 0); % 800 is the minimum limo_glm_handling accepts
save(fullfile(d,'Yr.mat'), 'Yr', '-v7.3');
save(fullfile(d,'LIMO.mat'), 'LIMO', '-v7.3');
evalc('limo_random_robust(4, Yr, x, 1, LIMO, ''zscore'', ''Yes'', ''go'', ''Yes'');');
testCase.TestData.dir = d;
testCase.TestData.Yr  = Yr;
end

function teardownOnce(testCase)
cd(testCase.TestData.origdir);
rmdir(testCase.TestData.dir, 's');
rng(testCase.TestData.random);
end

function testIdenticalChannelsShareEachDraw(testCase)
d   = testCase.TestData.dir;
bt  = load(fullfile(d,'H0','boot_table.mat')); bt = bt.boot_table;
H0  = load(fullfile(d,'H0','Covariate_effect_1_desc-H0.mat')); H0 = H0.H0_Covariate_effect;
verifyEqual(testCase, bt{1}, bt{2});
verifyEqual(testCase, squeeze(H0(1,:,1,:)), squeeze(H0(2,:,1,:)), ...
    'Identical channels must give the same null F on every draw');
end

function testNullDrawsFollowTheBootTable(testCase)
% draw B is the regression of Y(boot_table(:,B),:) on the design left in place
d    = testCase.TestData.dir;
bt   = load(fullfile(d,'H0','boot_table.mat')); bt = bt.boot_table;
B0   = load(fullfile(d,'H0','Betas_desc-H0.mat')); B0 = B0.H0_Betas;
LIMO = load(fullfile(d,'LIMO.mat')); LIMO = LIMO.LIMO;
Y    = squeeze(testCase.TestData.Yr(1,:,:))';
for B = [1 400 800]
    expected = LIMO.design.X \ Y(bt{1}(:,B),:);
    verifyEqual(testCase, squeeze(B0(1,:,:,B))', expected, 'AbsTol', 1e-10);
end
end

function testContrastReplaysTheSameDraws(testCase)
% the F contrast [1 0] tests the same slope as the covariate effect, so its
% null distribution must be the saved one, and the same at every call
d    = testCase.TestData.dir;
Yr   = testCase.TestData.Yr;
H0   = load(fullfile(d,'H0','Covariate_effect_1_desc-H0.mat')); H0 = squeeze(H0.H0_Covariate_effect(:,:,1,:));
B0   = load(fullfile(d,'H0','Betas_desc-H0.mat')); B0 = B0.H0_Betas;
LIMO = load(fullfile(d,'LIMO.mat')); LIMO = LIMO.LIMO;
LIMO.contrast{1} = struct('C', [1 0], 'V', 'F');
save(fullfile(d,'LIMO.mat'), 'LIMO', '-v7.3');
evalc('limo_contrast(fullfile(d,''Yr.mat''), fullfile(d,''Betas.mat''), LIMO, 1, 1);');
evalc('limo_contrast(Yr, B0, LIMO, 1, 2);');
run1 = load(fullfile(d,'H0','ess_1_desc-H0.mat')); run1 = squeeze(run1.H0_ess(:,:,1,:));
evalc('limo_contrast(Yr, B0, LIMO, 1, 2);');
run2 = load(fullfile(d,'H0','ess_1_desc-H0.mat')); run2 = squeeze(run2.H0_ess(:,:,1,:));
verifyEqual(testCase, run1, run2);
verifyEqual(testCase, run1, H0, 'RelTol', 1e-8, 'AbsTol', 1e-10);
end
