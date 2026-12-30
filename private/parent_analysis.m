function parent = parent_analysis(folder)
% Find the nearest analysis above a destination. Inspect the MAT directory
% without loading any data. If it cannot be read, assume it is an analysis.
parent = fileparts(folder);
while true
    marker = fullfile(parent,'LIMO.mat');
    if isfile(marker)
        try
            vars = whos('-file',marker,'LIMO');
        catch
            return
        end
        if ~isempty(vars)
            return
        end
    end
    if strcmp(parent,fileparts(parent))
        parent = '';
        return
    end
    parent = fileparts(parent);
end
