function boot_table = limo_create_boot_table(data,nboot,groups)

% Builds a table of data to resample such as almost the same resampling is
% applied across channels. At the 2nd level, not all subjects have the same
% channels because missing data can be treated as NaN. The boot_table has 
% indexes which are common to all channels + some other indexes specific
% to channels where there are some NaNs.
%
% For repeated measures (Time-Frequency, Repeated meaures ANOVA, etc)
% call this function inputing 1 measure and apply the created table
% to all measures
%
% FORMAT: boot_table = limo_create_boot_table(data,nboot)
%         boot_table = limo_create_boot_table(data,nboot,groups)
%
% INPUT: data: a 3D matrix [channels x time frames x subjects];
%        nboot: the number of bootstraps to do
%        groups: optional group vector [subjects x 1] or binary group
%                indicator matrix [subjects x groups] to resample within
%                each group at its original size
%
% OUTPUT: boot_table is a cell array with one resampling matrix per
%         channel
%
% Cyril Pernet 
% ------------------------------
%  Copyright (C) LIMO Team 2020

%% edit default
Nmin = 3; % this is the minimum number of different trials/subjects 
          % if too low, the variance is too low and the stat values will be
          % too high see Pernet et al. 2014

%% start
% check data for NaNs
nsubj  = size(data,3);
chdata = reshape(data(:,1,:), [size(data,1), nsubj]);

if sum(sum(isnan(chdata),2)==nsubj) ~=0
    disp('some channels are empty (full of NaN) - still making the table but some cells will be empty')
end

if (sum((nsubj - sum(isnan(chdata),2))<=3)) ~=0
    disp('some cells have a very low count <=3 ; bootstrapping cannot work - still making the table but some cells will be empty')
end

% resolve group slots (default: single group covering all subjects)
if nargin < 3 || isempty(groups)
    gp_slots = {(1:nsubj)'};
elseif isvector(groups) && numel(groups) == nsubj
    gvec = groups(:);
    if any(isnan(gvec))
        error('groups cannot contain NaN');
    end
    gp_vals  = unique(gvec);
    gp_slots = cell(1, numel(gp_vals));
    for g = 1:numel(gp_vals)
        gp_slots{g} = find(gvec == gp_vals(g));
    end
elseif size(groups,1) == nsubj
    if any(sum(groups ~= 0, 2) ~= 1)
        error('Each subject must belong to exactly one group');
    end
    keep_cols = find(any(groups ~= 0, 1));
    gp_slots  = cell(1, numel(keep_cols));
    for g = 1:numel(keep_cols)
        gp_slots{g} = find(groups(:, keep_cols(g)) ~= 0);
    end
else
    error('groups must match the subject dimension of data');
end

% create boot_table
boot_index = zeros(nsubj,nboot);
if nsubj-1 <= Nmin
    error(['Not enough subjects in dataset - need at least ' num2str(Nmin) ' subjects']);
end
if numel(gp_slots) > 1 && any(cellfun(@numel, gp_slots) < 2)
    error('Not enough subjects in each group - need at least 2 subjects per group');
end

for B = 1:nboot
    for g = 1:numel(gp_slots)
        slots = gp_slots{g};
        ng    = numel(slots);
        min_u = min(Nmin, max(1, ng - 1));
        while true
            tmp = randi(ng,ng,1);
            if length(unique(tmp)) >= min_u % at least Nmin different observations per boot 
                boot_index(slots,B) = slots(tmp);
                break
            end
        end
    end
end
clear tmp

% loop per channel, if no nan use boot_index else map valid subjects per group
boot_table = cell(1, size(data,1));
array = find(sum(isnan(chdata),2) < nsubj-3);
clear chdata

for e = numel(array):-1:1
    channel       = array(e);
    tmp           = reshape(data(channel,:,:), [size(data,2), nsubj]); % 2D
    bad_subjects  = find(isnan(tmp(1,:)));
    good_subjects = find(~isnan(tmp(1,:)));
    
    if ~isempty(bad_subjects)
        good_mask = false(nsubj,1);
        good_mask(good_subjects) = true;
        map_to_good = zeros(nsubj,1);
        map_to_good(good_subjects) = (1:numel(good_subjects))';

        empty_gp = false;
        good_gp  = cell(1, numel(gp_slots));
        comp_gp  = cell(1, numel(gp_slots));
        for g = 1:numel(gp_slots)
            orig_g     = gp_slots{g};
            good_gp{g} = orig_g(good_mask(orig_g));
            if isempty(good_gp{g})
                empty_gp = true;
                break
            end
            comp_gp{g} = map_to_good(good_gp{g});
        end

        if ~empty_gp
            boot_index2 = zeros(numel(good_subjects),nboot);
            for c = 1:nboot
                for g = 1:numel(gp_slots)
                    orig_g  = gp_slots{g};
                    valid_g = good_gp{g};
                    ng_good = numel(valid_g);
                    col_g   = boot_index(orig_g,c);
                    current = reshape(col_g(good_mask(col_g)), [], 1); % keep resampling of good subjects
                    add     = ng_good - numel(current);
                    if add > 0
                        extra    = reshape(valid_g(randi(ng_good,add,1)), [], 1);
                        new_boot = [current ; extra];
                    else
                        new_boot = current(1:ng_good);
                    end
                    boot_index2(comp_gp{g},c) = map_to_good(new_boot);
                end
            end
            boot_table{channel} = boot_index2;
        end
    else
        boot_table{channel} = boot_index;
    end
end

