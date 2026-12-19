function test_chunked_bootstrap
% Self-contained correctness tests for the chunked LIMO bootstrap.
%
%   * equivalence : the chunked H0 is IDENTICAL to the original (non-chunked)
%                   accumulation for the same boot_table -- proven against an
%                   inline copy of the previous limo_random_robust loop.
%   * granularity : the result does not depend on chunk size (cases 1, 2, 3).
%   * resume      : direct engine call after losing chunk files recomputes only
%                   the missing chunks and leaves the merged H0 unchanged.
%   * add-more    : direct engine call extending nboot leaves earlier draws
%                   untouched (top-level entry points clear prior H0 on rerun).
%   * rerun/share : rerunning an analysis clears stale H0, while pairwise
%                   contrasts inside a 1-way robust ANOVA folder preserve the
%                   ANOVA and earlier contrast H0 files without reusing chunks.
%
% Uses the LIMO default method (Trimmed Mean). Requires the LIMO toolbox on
% the path (limo_random_robust, limo_yuend_ttest, limo_ttest, limo_yuen_ttest,
% limo_trimci, limo_trimmed_mean, limo_create_boot_table).

rng(7);
nchan = 12; nframes = 30; nboot = 60; meth = 'Trimmed Mean';
allok = true;

% ---- CASE 3 (paired): equivalence to the original non-chunked loop ----
d1 = randn(nchan,nframes,18); d2 = d1 + 0.25*randn(nchan,nframes,18);
dc = tempname; mkdir(dc);
L  = mk(dc,nboot,meth); L.design.bootstrap_chunk = 20;     % -> 3 chunks
limo_random_robust(3, d1, d2, [1 2], L);
bn3 = 'Paired_Samples_Ttest_parameter_1_2_desc-H0';
Hc  = ld(fullfile(dc,'H0',[bn3 '.mat']),'H0_paired_samples');
bt  = ld(fullfile(dc,'H0','boot_table.mat'),'boot_table');
array = intersect(find(~isnan(d1(:,1,1))), find(~isnan(d2(:,1,1))));
Href = ref_paired(d1, d2, bt, array, nboot, true);          % inline original algorithm
allok = report('case3 chunked == original non-chunked loop', isequaln(Hc,Href), maxdiff(Hc,Href)) & allok;

% engine resume: drop the merged H0 + 2 of 3 chunk files, rerun chunked engine
delete(fullfile(dc,'H0',[bn3 '.mat']));
cf = dir(fullfile(dc,'H0','chunks','H0_paired_samples_chunk_*.mat'));
for k = 1:min(2,numel(cf)), delete(fullfile(cf(k).folder,cf(k).name)); end
d1c = d1 - repmat(limo_trimmed_mean(d1),[1 1 size(d1,3)]);
d2c = d2 - repmat(limo_trimmed_mean(d2),[1 1 size(d2,3)]);
bopts = struct('chunk_size', 20);
limo_bootstrap_chunked(fullfile(dc,'H0',[bn3 '.mat']), 'H0_paired_samples', ...
    [nchan nframes 2 nboot], array, nboot, @(ch,br) limo_boot_paired_channel(d1c,d2c,bt,ch,br,true), bopts);
Hr = ld(fullfile(dc,'H0',[bn3 '.mat']),'H0_paired_samples');
allok = report('case3 resume after losing chunks == full', isequaln(Hc,Hr), 0) & allok;

% engine add-more: extend 60 -> 100, earlier bootstraps unchanged
bt2 = limo_boot_table_get(fullfile(dc,'H0','boot_table.mat'),'boot_table',d1,100);
limo_bootstrap_chunked(fullfile(dc,'H0',[bn3 '.mat']), 'H0_paired_samples', ...
    [nchan nframes 2 100], array, 100, @(ch,br) limo_boot_paired_channel(d1c,d2c,bt2,ch,br,true), bopts);
Hm = ld(fullfile(dc,'H0',[bn3 '.mat']),'H0_paired_samples');
allok = report('case3 add-more 60->100 prefix unchanged', size(Hm,4)==100 && isequaln(Hm(:,:,:,1:nboot),Hr), 0) & allok;

% re-running analysis in same directory deletes old H0 (issue #250)
L0 = mk(dc,0,meth);
limo_random_robust(3, d1, d2, [1 2], L0);
allok = report('case3 rerun with nboot=0 removes stale H0', ...
    ~isfile(fullfile(dc,'H0',[bn3 '.mat'])) && ~isfolder(fullfile(dc,'H0')), 0) & allok;

% shared folder: 1-way robust ANOVA + two pairwise contrasts keep separate H0s
g1 = randn(nchan,nframes,8); g2 = randn(nchan,nframes,7) + 0.4; g3 = randn(nchan,nframes,9) - 0.5;
da = tempname; mkdir(da);
La = mk(da,nboot,meth); La.Level = 2; La.data.chanlocs = [];
La.design.name = '1-Way ANOVA'; La.design.bootstrap_chunk = 20;
limo_random_robust(5, cat(3,g1,g2,g3), [ones(8,1);2*ones(7,1);3*ones(9,1)], 0, La, 'go', 'yes');
La_saved = ld(fullfile(da,'LIMO.mat'),'LIMO');
Ha0 = ld(fullfile(da,'H0','Condition_effect_1_desc-H0.mat'),'H0_Condition_effect');

limo_contrast_execute(La_saved, struct('C',[1 -1 0],'F',0));
close(findall(0,'Type','figure'));
H12_0 = ld(fullfile(da,'H0','Two_Samples_Ttest_parameter_1_2_desc-H0.mat'),'H0_two_samples');

rng(5150);
limo_contrast_execute(La_saved, struct('C',[1 0 -1],'F',0));
close(findall(0,'Type','figure'));

dref13 = tempname; mkdir(dref13);
Lr13 = mk(dref13,nboot,'Generalized Welch''s method'); Lr13.design.bootstrap_chunk = 20;
rng(5150);
limo_random_robust(2, g1, g3, [1 3], Lr13);
H13_ref = ld(fullfile(dref13,'H0','Two_Samples_Ttest_parameter_1_3_desc-H0.mat'),'H0_two_samples');

has_all3 = isfile(fullfile(da,'H0','Condition_effect_1_desc-H0.mat')) && ...
           isfile(fullfile(da,'H0','Two_Samples_Ttest_parameter_1_2_desc-H0.mat')) && ...
           isfile(fullfile(da,'H0','Two_Samples_Ttest_parameter_1_3_desc-H0.mat'));
Ha1  = ld(fullfile(da,'H0','Condition_effect_1_desc-H0.mat'),'H0_Condition_effect');
H12_1 = ld(fullfile(da,'H0','Two_Samples_Ttest_parameter_1_2_desc-H0.mat'),'H0_two_samples');
H13  = ld(fullfile(da,'H0','Two_Samples_Ttest_parameter_1_3_desc-H0.mat'),'H0_two_samples');
allok = report('shared ANOVA + 2 contrasts keep own H0s', ...
    has_all3 && isequaln(Ha0,Ha1) && isequaln(H12_0,H12_1) && isequaln(H13,H13_ref), ...
    maxdiff(H13,H13_ref)) & allok;

La0 = La_saved; La0.design.bootstrap = 0;
limo_random_robust(2, g1, g3, [1 3], La0);
allok = report('shared folder nboot=0 drops only target H0', ...
    ~isfile(fullfile(da,'H0','Two_Samples_Ttest_parameter_1_3_desc-H0.mat')) && ...
    isfile(fullfile(da,'H0','Condition_effect_1_desc-H0.mat')) && ...
    isfile(fullfile(da,'H0','Two_Samples_Ttest_parameter_1_2_desc-H0.mat')), 0) & allok;

% ---- granularity: chunk size must not change the result (cases 1,2,3) ----
allok = gran_paired(d1,d2,nboot,meth) & allok;
allok = gran_onesample(randn(nchan,nframes,20),nboot,meth) & allok;
allok = gran_twosample(randn(nchan,nframes,20),randn(nchan,nframes,17),nboot,meth) & allok;

fprintf('-----------------------------------------------\n');
if allok, disp('ALL PASS'); else, error('test_chunked_bootstrap: FAIL'); end
end

% ---------- inline reference = previous (non-chunked) paired loop ----------
function H0 = ref_paired(data1, data2, boot_table, array, nboot, trimmed)
if trimmed
    d1c = data1 - repmat(limo_trimmed_mean(data1),[1 1 size(data1,3)]);
    d2c = data2 - repmat(limo_trimmed_mean(data2),[1 1 size(data2,3)]);
else
    d1c = data1 - repmat(nanmean(data1,3),[1 1 size(data1,3)]);
    d2c = data2 - repmat(nanmean(data2,3),[1 1 size(data2,3)]);
end
H0 = NaN(size(data1,1), size(data1,2), 2, nboot);
for e = 1:numel(array)
    ch = array(e);
    tmp = d1c(ch,:,:); Y1 = tmp(1,:,find(~isnan(tmp(1,1,:))));
    tmp = d2c(ch,:,:); Y2 = tmp(1,:,find(~isnan(tmp(1,1,:))));
    for b = 1:nboot
        if trimmed
            [t,~,~,~,p,~,~] = limo_yuend_ttest(Y1(1,:,boot_table{ch}(:,b)),Y2(1,:,boot_table{ch}(:,b)));
        else
            [~,~,~,~,~,t,p] = limo_ttest(1,Y1(1,:,boot_table{ch}(:,b)),Y2(1,:,boot_table{ch}(:,b)),.05);
        end
        H0(ch,:,1,b) = t; H0(ch,:,2,b) = p;
    end
end
end

% ---------- granularity checks (chunk=small vs chunk=nboot) ----------
function ok = gran_paired(d1,d2,nboot,meth)
A = runchunk(@(L)limo_random_robust(3,d1,d2,[1 2],L), 'Paired_Samples_Ttest_parameter_1_2_desc-H0','H0_paired_samples',nboot,meth,17,   4243);
B = runchunk(@(L)limo_random_robust(3,d1,d2,[1 2],L), 'Paired_Samples_Ttest_parameter_1_2_desc-H0','H0_paired_samples',nboot,meth,nboot,4243);
ok = report('case3 chunk-size invariance', isequaln(A,B), maxdiff(A,B));
end
function ok = gran_onesample(d,nboot,meth)
A = runchunk(@(L)limo_random_robust(1,d,1,L), 'One_Sample_Ttest_parameter_1_desc-H0','H0_one_sample',nboot,meth,17,   4244);
B = runchunk(@(L)limo_random_robust(1,d,1,L), 'One_Sample_Ttest_parameter_1_desc-H0','H0_one_sample',nboot,meth,nboot,4244);
ok = report('case1 chunk-size invariance', isequaln(A,B), maxdiff(A,B));
end
function ok = gran_twosample(g1,g2,nboot,meth)
A = runchunk(@(L)limo_random_robust(2,g1,g2,[1 2],L), 'Two_Samples_Ttest_parameter_1_2_desc-H0','H0_two_samples',nboot,meth,17,   4245);
B = runchunk(@(L)limo_random_robust(2,g1,g2,[1 2],L), 'Two_Samples_Ttest_parameter_1_2_desc-H0','H0_two_samples',nboot,meth,nboot,4245);
ok = report('case2 chunk-size invariance', isequaln(A,B), maxdiff(A,B));
end
function H = runchunk(callfun, boot_name, var, nboot, meth, csz, seed)
% Seed the RNG identically for the small-chunk and full-chunk runs so both build
% the SAME boot_table (limo_create_boot_table draws from the global RNG, once,
% before chunking). With a shared seed the two runs compare the same resampling
% at different chunk sizes -- which is exactly the invariance being tested.
% (Without this, each run drew an independent unseeded boot_table, so the check
% compared two different resamplings and spuriously failed.)
if nargin >= 7 && ~isempty(seed), rng(seed); end
d = tempname; mkdir(d); L = mk(d,nboot,meth); L.design.bootstrap_chunk = csz;
callfun(L); H = ld(fullfile(d,'H0',[boot_name '.mat']),var);
end

% ---------- helpers ----------
function L = mk(d,nboot,meth)
L = struct('dir',d,'Analysis','Time','Type','Channels');
L.design.bootstrap = nboot; L.design.tfce = 0; L.design.method = meth;
end
function v = ld(f,name), S = load(f); v = S.(name); end
function d = maxdiff(a,b), m=~isnan(a)&~isnan(b); if any(m(:)), d=max(abs(a(m)-b(m))); else, d=0; end, end
function ok = report(nm,ok,md)
if ok, fprintf('  [PASS] %-42s (max|diff|=%.2e)\n',nm,md);
else,  fprintf('  [FAIL] %-42s (max|diff|=%.2e)\n',nm,md); end
end
