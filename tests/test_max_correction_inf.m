function tests = test_max_correction_inf
% Infinite maxima under H0 stay in the null distribution of
% limo_max_correction (issue #259). Run with runtests('test_max_correction_inf')
% Requires limo_max_correction and limo_trimci on the path.
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
% session override so that the parfor of limo_max_correction starts no pool
% (as tests/test_command_line.m does, the saved preferences are not changed)
matlabSettings = settings;
poolSetting    = matlabSettings.parallel.client.pool.AutoCreate;
hadTemporary   = hasTemporaryValue(poolSetting);
oldTemporary   = [];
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

function testInfiniteMaximaAreKept(testCase)
% example of issue #259: 5 subjects, same data in a 2 x 2 map, every ordered
% resample with at least 3 different subjects (what limo_create_boot_table
% accepts), 20% trimmed mean t-test under H0 (data centred on the trimmed mean)
x        = [15 16 17 21 22];
data     = repmat(reshape(x,1,1,5),[2 2 1]);
observed = abs(limo_trimci(data));                    % t = 9.32978
centred  = data - 18;                                 % trimmed mean is 18
[i1,i2,i3,i4,i5] = ndgrid(1:5);
index    = [i1(:) i2(:) i3(:) i4(:) i5(:)];
index    = index(arrayfun(@(r) numel(unique(index(r,:))),1:size(index,1)) >= 3,:);
nboot    = size(index,1);                             % 2820 resamples
bootM    = NaN(2,2,nboot);
for b = 1:nboot
    bootM(:,:,b) = abs(limo_trimci(centred(:,:,index(b,:))));
end
maxM = squeeze(max(max(bootM,[],1),[],2));
verifyEqual(testCase,nboot,2820);
verifyEqual(testCase,sum(isinf(maxM)),200);
verifyEqual(testCase,observed(1),9.32978,'AbsTol',1e-5);
verifyGreaterThan(testCase,observed(1),max(maxM(isfinite(maxM)))); % above every finite draw

[mask,p_val,max_th] = verifyWarning(testCase, ...
    @() limo_max_correction(observed,bootM,0.05,0),'limo_max_correction:InfiniteMaxima');
verifyEqual(testCase,p_val,repmat(200/2820,2,2),'AbsTol',1e-12);
verifyEqual(testCase,max_th,Inf);
verifyFalse(testCase,any(mask(:)));
end

function testFiniteMaximaUnchanged(testCase)
% without infinite maxima nothing changes and no warning is issued
bootM = repmat(reshape(1:1000,1,1,1000),[2 2 1]);
M     = [949 950; 951 1001];
[mask,p_val,max_th] = verifyWarningFree(testCase,@() limo_max_correction(M,bootM,0.05,0));
verifyEqual(testCase,max_th,950);
verifyEqual(testCase,mask,logical([0 1; 1 1]));
verifyEqual(testCase,p_val,[0.051 0.050; 0.049 0.001],'AbsTol',1e-12);
end

function testWarningMatchesThreshold(testCase)
% 31 infinite draws of 615 are more than 5% of the draws, but the threshold
% index round(0.95*615) = 584 is still a finite draw: the warning must not
% say that the threshold is infinite
bootM = repmat(reshape([1:584 Inf(1,31)],1,1,615),[2 2 1]);
lastwarn('');
w = warning('off','limo_max_correction:InfiniteMaxima');
[mask,~,max_th] = limo_max_correction([583 584; 585 600],bootM,0.05,0);
warning(w);
msg = lastwarn;
verifyEqual(testCase,max_th,584);
verifyEqual(testCase,mask,logical([0 1; 1 1]));
verifySubstring(testCase,msg,'31 of 615 bootstrap maxima are infinite');
verifyEmpty(testCase,strfind(msg,'therefore infinite'));
end
