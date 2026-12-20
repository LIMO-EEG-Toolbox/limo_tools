function tests = test_max_cluster_ties
% Regression tests for tie handling and noninteger percentile ranks in
% maximum and cluster multiple-comparison corrections (issue #252).
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
root = fileparts(fileparts(mfilename('fullpath')));
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(root));
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'external')));
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'external', 'psom')));
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'limo_cluster_functions')));
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'help')));
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'tests', 'fixtures', 'no_dialogs')));
matlabSettings = settings;
poolSetting = matlabSettings.parallel.client.pool.AutoCreate;
hadTemporary = hasTemporaryValue(poolSetting);
oldTemporary = [];
if hadTemporary, oldTemporary = poolSetting.TemporaryValue; end
testCase.addTeardown(@restorePoolSetting, poolSetting, hadTemporary, oldTemporary);
poolSetting.TemporaryValue = false;
end

function restorePoolSetting(setting, existed, value)
if existed
    setting.TemporaryValue = value;
else
    clearTemporaryValue(setting);
end
end

function testMaxCorrectionTiesAndNonintegerRanks(testCase)
[mask0, p0] = limo_max_correction(zeros(2), zeros(2, 2, 1000), 0.05, 0);
verifyEqual(testCase, mask0, false(2, 2));
verifyEqual(testCase, p0, ones(2, 2), 'AbsTol', 1e-12);

bootM = zeros(2, 2, 811);
bootM(1, 1, :) = 1:811;
M = [770.5 771; 771.5 772];
[mask, pval, maxTh] = limo_max_correction(M, bootM, 0.05, 0);
verifyEqual(testCase, maxTh, 771);
verifyEqual(testCase, mask, [false false; true true]);
verifyEqual(testCase, pval, [41 41; 40 40] / 811, 'AbsTol', 1e-12);
end

function testStatValuesAllZeroTfceDoesNotReject(testCase)
folder = tempname;
mkdir(folder);
mkdir(fullfile(folder, 'tfce'));
mkdir(fullfile(folder, 'H0'));
oldFolder = pwd;
cleanup = onCleanup(@() restoreFolder(oldFolder, folder));
cd(folder);

LIMO = struct('Level', 2, 'dir', folder, 'Analysis', 'Time', 'Type', 'Channels');
save(fullfile(folder, 'LIMO.mat'), 'LIMO');
one_sample = zeros(2, 3, 5);
one_sample(:, :, 5) = 1;
save(fullfile(folder, 'One_Sample_Ttest_parameter_1.mat'), 'one_sample');
tfce_one_sample = zeros(2, 3);
save(fullfile(folder, 'tfce', 'One_Sample_Ttest_parameter_1_desc-tfce.mat'), 'tfce_one_sample');
tfce_H0_one_sample = zeros(2, 3, 100);
save(fullfile(folder, 'H0', 'One_Sample_Ttest_parameter_1_desc-tfceH0.mat'), 'tfce_H0_one_sample');

[pval, mask] = limo_stat_values('One_Sample_Ttest_parameter_1.mat', 0.05, 3, LIMO);
verifyEqual(testCase, logical(mask), false(2, 3));
verifyEqual(testCase, pval, ones(2, 3), 'AbsTol', 1e-12);
clear cleanup;
end

function testClusterTestTiesAndNonintegerRanks(testCase)
neighb = [0 1; 1 0];
[mask0, pval0] = limo_cluster_test(zeros(2, 2), zeros(2, 2), zeros(1000, 1), neighb, 1, 0.05);
verifyEqual(testCase, mask0, zeros(2, 2));
verifyTrue(testCase, all(isnan(pval0(:))));

[maskLow, pvalLow, ~, th] = limo_cluster_test(repmat(770.5 / 4, 2, 2), zeros(2, 2), (1:811)', neighb, 1, 0.05);
verifyEqual(testCase, th, 771);
verifyEqual(testCase, maskLow, zeros(2, 2));
verifyTrue(testCase, all(isnan(pvalLow(:))));

[maskHigh, pvalHigh] = limo_cluster_test(repmat(771.5 / 4, 2, 2), zeros(2, 2), (1:811)', neighb, 1, 0.05);
verifyEqual(testCase, maskHigh > 0, true(2, 2));
verifyEqual(testCase, pvalHigh, repmat(40 / 811, 2, 2), 'AbsTol', 1e-12);
end

function testEclusterAndTfclusterTiesAndNonintegerRanks(testCase)
[eth0, ebv0] = limo_ecluster_make(zeros(2, 4, 200), zeros(2, 4, 200), 0.05);
[esig0, ep0] = limo_ecluster_test(zeros(2, 4), zeros(2, 4), eth0, 0.05, ebv0);
verifyEqual(testCase, esig0.max_mask, zeros(2, 4));
verifyEqual(testCase, esig0.elec_mask, zeros(2, 4));
verifyTrue(testCase, all(isnan(ep0(:))));

bootf = zeros(2, 4, 811);
bootp = ones(2, 4, 811);
bootf(1, 1, :) = 1:811; bootp(1, 1, :) = 0.01;
bootf(2, 1, :) = 1:811; bootp(2, 1, :) = 0.01;
[eth, ebv] = limo_ecluster_make(bootf, bootp, 0.05);
orif = [770.5 0 771.5 0; 771 0 772 0];
orip = [0.01 1 0.01 1; 0.01 1 0.01 1];
[esig, ep] = limo_ecluster_test(orif, orip, eth, 0.05, ebv);
verifyEqual(testCase, esig.max_mask > 0, logical([0 0 1 0; 0 0 1 0]));
verifyEqual(testCase, esig.elec_mask > 0, logical([0 0 1 0; 0 0 1 0]));
verifyTrue(testCase, isnan(ep(1, 1)) && isnan(ep(2, 1)));
verifyEqual(testCase, [ep(1, 3) ep(2, 3)], [40 40] / 811, 'AbsTol', 1e-12);

tfth0 = struct('max', zeros(1, 200), 'elec', zeros(2, 200));
tfsig0 = limo_tfcluster_test(zeros(2, 2, 2), zeros(2, 2, 2), tfth0, 0.05);
verifyEqual(testCase, tfsig0.max_mask, zeros(2, 2, 2));
verifyEqual(testCase, tfsig0.elec_mask, zeros(2, 2, 2));
verifyEqual(testCase, tfsig0.max_pvalues, ones(2, 2, 2), 'AbsTol', 1e-12);

tfth = struct('max', 1:811, 'elec', [1:811; 1:811]);
tff = zeros(2, 2, 2); tfp = ones(2, 2, 2);
tff(1, 1, 1) = 770.5; tfp(1, 1, 1) = 0.01;
tff(2, 1, 1) = 771.5; tfp(2, 1, 1) = 0.01;
tfsig = limo_tfcluster_test(tff, tfp, tfth, 0.05);
verifyEqual(testCase, [tfsig.max_mask(1,1,1) tfsig.max_mask(2,1,1)], [0 1]);
verifyEqual(testCase, [tfsig.elec_mask(1,1,1) tfsig.elec_mask(2,1,1)], [0 1]);
verifyEqual(testCase, [tfsig.max_pvalues(1,1,1) tfsig.max_pvalues(2,1,1)], [41 40] / 811, 'AbsTol', 1e-12);
end

function testBootThresholdAndMstatValues(testCase)
[bmask0, bp0] = limo_boot_threshold(zeros(2), zeros(2, 2, 200), 0.05);
verifyEqual(testCase, bmask0, false(2, 2));
verifyEqual(testCase, bp0, ones(2, 2), 'AbsTol', 1e-12);

H0 = reshape(repmat(1:811, 4, 1), 2, 2, 811);
[bmask, bp] = limo_boot_threshold([770.5 771; 771.5 772], H0, 0.05);
verifyEqual(testCase, bmask, [false false; true true]);
verifyEqual(testCase, bp, [41 41; 40 40] / 811, 'AbsTol', 1e-12);

folder = tempname;
mkdir(folder);
mkdir(fullfile(folder, 'H0'));
oldFolder = pwd;
cleanup = onCleanup(@() restoreFolder(oldFolder, folder));
cd(folder);

R2 = zeros(3, 5);
R2(:, 2) = [0; 770.5; 771.5];
H0_R2 = zeros(3, 5, 811);
H0_R2(1, 2, :) = 0;
H0_R2(2, 2, :) = 1:811;
H0_R2(3, 2, :) = 1:811;
save('R2.mat', 'R2');
save(fullfile('H0', 'H0_R2.mat'), 'H0_R2');
LIMO = struct('design', struct('bootstrap', 1));
[mpval, mmask] = limo_mstat_values(1, 'R2.mat', 0.05, 1, LIMO, 'Roy');
verifyEqual(testCase, mmask, [false false true]);
verifyEqual(testCase, mpval, [1, 41 / 811, 40 / 811], 'AbsTol', 1e-12);
clear cleanup;
end

function testSingleChannelLimoClustering(testCase)
[mask0, pval0] = limo_clustering(zeros(1, 6), zeros(1, 6), zeros(1, 6, 200), zeros(1, 6, 200), struct(), 2, 0.05, 0);
verifyEqual(testCase, mask0, zeros(1, 6));
verifyTrue(testCase, all(isnan(pval0(:))));

bootM = zeros(1, 10, 811);
bootP = ones(1, 10, 811);
bootM(1, 1, :) = 1:811;
bootP(1, 1, :) = 0.01;
M = [770.5 0 771 0 400 371.5 0 400 405 0];
P = [0.01  1 0.01 1 0.01 0.01 1 0.01 0.01 1];
[mask, pval, maxTh] = limo_clustering(M, P, bootM, bootP, struct(), 2, 0.05, 0);
verifyEqual(testCase, maxTh, 771);
verifyEqual(testCase, mask > 0, logical([0 0 0 0 1 1 0 1 1 0]));
verifyTrue(testCase, all(isnan(pval([1 2 3 4 7 10]))));
verifyEqual(testCase, pval(5:6), [40 40] / 811, 'AbsTol', 1e-12);
verifyEqual(testCase, pval(8:9), [7 7] / 811, 'AbsTol', 1e-12);
end

function testYuenTtestBootClusterMask(testCase)
oldRng = rng(1, 'twister');
cleanup = onCleanup(@() rng(oldRng));
neighb = ones(4) - eye(4);
a = randn(4, 6, 20) + 4;
b = randn(4, 6, 20);
[~, ~, ~, ~, ~, ~, ~, ~, clusterMaskSig] = limo_yuen_ttest_boot(a, b, 20, 0.05, 100, 2, neighb);
verifyEqual(testCase, clusterMaskSig, true(4, 6));

[~, ~, ~, ~, ~, ~, ~, ~, clusterMaskNull] = limo_yuen_ttest_boot(b, b, 20, 0.05, 100, 2, neighb);
verifyEqual(testCase, clusterMaskNull, false(4, 6));
clear cleanup;
end

function restoreFolder(oldFolder, tempFolder)
cd(oldFolder);
if isfolder(tempFolder)
    rmdir(tempFolder, 's');
end
end
