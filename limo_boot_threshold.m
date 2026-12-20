function [mask,pvalues]= limo_boot_threshold(values,H0_values,p)
% computes the cell-wise p value using bootrap 
% 
% FORMAT: [mask,values]= limo_boot_threshold(values,H0_values,p)
% 
% INPUTs: values    = observed data (e.g. F values)
%         H0_values = distrutions of null values (e.g. bootstrap F)
%         p value   = threshold the apply for significance
%   
% OUTPUTS: mask     = significant p values
%          pvalues  = the p values from comparing values to H0_values
%
% Reference:
% Hemerik, J. & Goeman, J. (2018). Exact testing with random permutations.
% TEST, 27(4), 811-825. https://doi.org/10.1007/s11749-017-0571-1
%
% Cyril Pernet
% ------------------------------------------------------------------
%  Copyright (C) LIMO Team 2019

tmp = NaN(size(values,1),size(values,2));
sorted_values = sort(H0_values,3); clear H0_values;
nvalid = sum(~isnan(sorted_values),3); % NaN null draws are not counted, a cell without any valid draw gets p = NaN
if all(sorted_values(:))>=0 % i.e. F values
    for row = 1:size(values,1)
        for column = 1:size(values,2)
            if ~isnan(values(row,column))
                tmp(row,column) = sum(squeeze(sorted_values(row,column,:)) >= values(row,column));
            end
        end
    end
    pvalues = tmp ./ nvalid; % p values
    mask    = pvalues <= p;
else % i.e. T values
    low  = round(p*size(sorted_values,3)/2);
    high = size(sorted_values,3) - low;
    mask = (values <= sorted_values(:,:,low))+(values >= sorted_values(:,:,high));
    for row = 1:size(values,1)
        for column = 1:size(values,2)
            tmp(row,column) = sum(values(row,column)>squeeze(sorted_values(row,column,:)));
        end
    end
    pvalues = min((tmp ./ nvalid), 1- (tmp ./ nvalid)) ; % p values
end