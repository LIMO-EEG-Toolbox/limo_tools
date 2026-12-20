function [mask, pval, maxval, maxclustersum_th] = limo_cluster_test(ori_f,ori_p,boot_maxclustersum,channeighbstructmat,minnbchan,alphav)

% limo_cluster_test finds clusters of significant F values, computes the
% sum of F values inside each cluster, and compares that sum to a threshold
% sum of F values expected by chance (for t test - use t^2).
%
% FORMAT: [mask, pval, L, maxval, maxclustersum_th] = limo_cluster_test(ori_f,ori_p,boot_maxclustersum,channeighbstructmat,minnbchan,alphav)
%
% INPUTS: ori_f: 3D or 2D matrix of observed F values 
%         ori_p: 3D or 2D matrix of observed P values 
%         boot_maxclustersum = distribution of cluster maxima observed under H0 
%         channeighbstructmat = output of limo_ft_neighbourselection
%         minnbchan = minimum number of channels, default = 2
%         alpha level, default 0.05
%
% OUTPUTS: mask = 3D or 2D logical matrix of significant effects corrected
%                 for multiple comparisons by a cluster test
%          pval = corrected p values of significant clusters
%          maxval = maximum observed cluster mass
%          maxclustersum_th = max cluster sum (1-alpha) bootstrap threshold
%
% See also limo_clustering limo_getcluster_test limo_getclustersum
%
% Reference:
% Hemerik, J. & Goeman, J. (2018). Exact testing with random permutations.
% TEST, 27(4), 811-825. https://doi.org/10.1007/s11749-017-0571-1
% 
% Guillaume Rousselet & Cyril Pernet
% ------------------------------
%  Copyright (C) LIMO Team 2019


if nargin<5; alphav=.05;  end
if nargin<4; minnbchan=2; end

% guard: the 3rd input is the vector of cluster mass maxima under H0 (one
% value per bootstrap), not the bootstrap maps themselves
if ~isvector(boot_maxclustersum)
    error('limo_cluster_test:InvalidInput', 'boot_maxclustersum must be a vector of maxima under H0 (one per bootstrap), not a %s array of bootstrap maps.', mat2str(size(boot_maxclustersum)));
end
if ~isequal(size(ori_f),size(ori_p))
    error('limo_cluster_test:InvalidInput', 'ori_f and ori_p must have the same size.');
end

% find clusters in the observed data
[posclusterslabelmat,nposclusters] = limo_findcluster(ori_p<=alphav,channeighbstructmat,minnbchan);

% get bootstrap parameters
nboot                              = length(boot_maxclustersum);
sort_clustermax                    = sort(boot_maxclustersum);
n                                  = sum(isnan(sort_clustermax)); 

% NaN present if there was no clusters under H0 - just warp around
% should not happen if using limo_getclustersum as it returns 0 in that case
if n == nboot
    error('no cluster max value found - check boot_maxclustersum parameter')
else
    sort_clustermax(isnan(sort_clustermax))=[];
    sort_clustermax = [NaN(n,1); sort_clustermax];
end
max_count        = sum((1:nboot) / nboot <= alphav);
U                = max(1, nboot - max_count);
maxclustersum_th = sort_clustermax(U);
fprintf('cluster mass threshold: %g\n',maxclustersum_th)

% compute the mask and corrected p-values: fraction of bootstrap maxima >= observed mass
mask = zeros(size(ori_f));
pval = NaN(size(ori_f));
cluster_label = 1; 
if nposclusters~=0
    for C = nposclusters:-1:1 % compute cluster sums & compare to bootstrap distribution
        maxval(C) = sum(ori_f(posclusterslabelmat==C));
        if ~isnan(maxval(C))
            p = sum(sort_clustermax(:) >= maxval(C))./nboot;
            if p == 0
                p = 1/nboot; % never 0
            end
            if p <= alphav
                mask(posclusterslabelmat==C) = cluster_label; % flag significant clusters
                pval(posclusterslabelmat==C) = p;
                cluster_label = cluster_label+1;
            end
        end
    end
end

% check again corrected p values are correct
if any(pval > alphav)
   error('some corrected p-values are above the set alpha value, which should not happen - this is a bug, please contact the LIMO team') 
end

% just for output
if exist('maxval','var')
     maxval = max(maxval);   % biggest cluster
else
     maxval = 0;
end

