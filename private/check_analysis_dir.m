function folder = check_analysis_dir(folder, check_parent, overwrite)
% Check the destination before writing data or clearing any previous results.
% First-level sessions and internal helper tests may have an analysis above.
if isempty(folder) || strlength(folder) == 0
    error('LIMO:InvalidDirectory','Please specify an analysis folder.')
end
folder = char(folder);
refuse_link(folder);
folder = absolute_folder(folder);
if nargin < 2 || check_parent
    parent = parent_analysis(folder);
    if ~isempty(parent)
        error('LIMO:NestedAnalysis', ['%s is inside the analysis folder %s.\n' ...
            'Please choose a folder outside that analysis.'],folder,parent)
    end
end

if nargin == 3 && overwrite
    % Only the default menu folder is replaced. Its own LIMO.mat is expected.
    % Two tests make parameter_N folders instead, see limo_random_select.
    [~,name] = fileparts(folder);
    design = '';
    if ~isfile(fullfile(folder,'LIMO.mat'))
        switch name
            case 'One_Sample_Ttest', design = 'Robust one sample t-test';
            case 'Regression',       design = 'Regression';
        end
    end
    check_tree(folder,true,design);
else
    % Check all three trees before removing the first. Other subject folders
    % under the working directory are not part of a normal fit.
    for sub = {'H0','tfce','TFCE'}
        check_tree(fullfile(folder,sub{1}),false,'');
    end
end
end

function folder = absolute_folder(folder)
% Resolve links in ancestors and ".." without a JVM. The menu or selector
% may be checking a new child before creating it.
if strcmp(folder,pwd), return, end
here = pwd;
restore = onCleanup(@() cd(here));
if isfolder(folder)
    cd(folder);
    folder = pwd;
else
    [parent,name,ext] = fileparts(folder);
    if ~isempty(parent), cd(parent); end
    folder = fullfile(pwd,[name ext]);
end
end

function check_tree(folder,own,design)
% own: a LIMO.mat directly in this folder is part of the analysis replaced.
% design: name of the analyses accepted in parameter_N folders, '' for none.
refuse_link(folder);
if ~isfolder(folder)
    return
end
entries = dir(folder);
if isempty(entries) || (~own && isfile(fullfile(folder,'LIMO.mat')))
    error('LIMO:NestedAnalysis', ['Cannot safely clear %s. It may contain another analysis.\n' ...
        'Please choose another folder.'],folder)
end
for entry = entries'
    if ismember(entry.name,{'.','..'}), continue, end
    child = fullfile(folder,entry.name);
    if entry.isdir
        check_tree(child,~isempty(design) && ...
            ~isempty(regexp(entry.name,'^parameter_\d+$','once')) && has_design(child,design),'');
    else
        % Includes dangling links, which dir does not mark as directories.
        refuse_link(child);
    end
end
end

function same = has_design(folder,design)
% The folder name does not say which test made it, its LIMO.mat does.
% If that cannot be read, it is not the same test.
try
    saved = load(fullfile(folder,'LIMO.mat'),'LIMO');
    same = saved.LIMO.Level == 2 && strcmp(saved.LIMO.design.name,design);
catch
    same = false;
end
end

function refuse_link(path)
% dir would interpret a literal asterisk in a descendant's name as a pattern.
if contains(path,'*')
    error('LIMO:NestedAnalysis','Cannot safely inspect %s. Please choose another folder.',path)
end
if ispc
    % Windows junctions as well as symbolic links have the reparse point bit.
    if ~isfolder(path) && ~isfile(path) && isempty(dir(path)), return, end
    attributes = System.IO.File.GetAttributes(path);
    linked = attributes.HasFlag(System.IO.FileAttributes.ReparsePoint);
elseif exist('isSymbolicLink','builtin') || exist('isSymbolicLink','file')
    linked = isSymbolicLink(path);
else
    % Before R2024b use the POSIX link test. Quote even embedded apostrophes.
    q = char(39);
    quoted = [q strrep(path,q,[q '"' q '"' q]) q];
    linked = system(['test -L ' quoted]) ~= 1;
end
if linked
    error('LIMO:NestedAnalysis','Cannot safely use the link %s. Please choose another folder.',path)
end
end
