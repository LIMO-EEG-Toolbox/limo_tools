function clean_H0_tfce(target_dir, stat_name, chunk_var, boot_tables)
% Remove previous H0 and tfce outputs before writing new analysis results.
% With 1 input, removes the entire H0 and tfce (TFCE) subfolders.
% With 4 inputs, removes only the H0, tfce, chunk, and boot_table files
% owned by stat_name, plus any H0/chunks, H0, or tfce directory left empty.

if isempty(target_dir) || ~isfolder(target_dir)
    return
end

if nargin < 2
    check_analysis_dir(target_dir,false);
    for sub = {'H0', 'tfce', 'TFCE'}
        p = fullfile(target_dir, sub{1});
        if isfolder(p)
            rmdir(p, 's');
        end
    end
    return
end

h0_dir = fullfile(target_dir, 'H0');
if isfolder(h0_dir)
    for f = [{[stat_name '_desc-H0.mat'], [stat_name '_desc-tfceH0.mat']}, boot_tables]
        fp = fullfile(h0_dir, f{1});
        if isfile(fp), delete(fp); end
    end
    chunk_dir = fullfile(h0_dir, 'chunks');
    if isfolder(chunk_dir)
        cf = dir(fullfile(chunk_dir, [chunk_var '_*']));
        for k = 1:numel(cf)
            delete(fullfile(cf(k).folder, cf(k).name));
        end
        rmdir_if_empty(chunk_dir);
    end
    rmdir_if_empty(h0_dir);
end

for sub = {'tfce', 'TFCE'}
    td = fullfile(target_dir, sub{1});
    if isfolder(td)
        fp = fullfile(td, [stat_name '_desc-tfce.mat']);
        if isfile(fp), delete(fp); end
        rmdir_if_empty(td);
    end
end
end

function rmdir_if_empty(d)
entries = dir(d);
if all(ismember({entries.name}, {'.', '..'}))
    rmdir(d);
end
end
