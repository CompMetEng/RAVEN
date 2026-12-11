function saveDeltaG(model, varargin)
% saveDeltaG  Save metDeltaG and rxnDeltaG to tab-delimited or CSV files.
%
% Writes a table with a header row and two columns (id, deltaG) for
% metabolites and one for reactions, one row per entity, in model order.
% Values are written as the model field holds them, so an entity with no
% value stored is written as NaN. A file is skipped when its path is '' or
% when the model lacks the corresponding field.
%
% The delimiter is a tab by default (tab-separated files, .tsv) and a comma
% for a file with the extension .csv. Set delimiter to write any other file.
%
% Parameters
% ----------
% model : struct
%     RAVEN model struct.
%
% Name-Value Arguments
% --------------------
% metFile : char
%     path to write the metabolite deltaG file to, or '' to skip.
% rxnFile : char
%     path to write the reaction deltaG file to, or '' to skip.
% delimiter : char
%     the delimiter of the files, for example '\t' or ','. 'auto' takes a
%     comma for the extension .csv and a tab for any other (default 'auto').
% verbose : logical
%     print a confirmation line per file written (default false).
%
% Examples
% --------
%     saveDeltaG(model, 'data/met_dG.tsv', 'data/rxn_dG.tsv');
%     saveDeltaG(model, 'metFile', 'data/met_dG.csv', 'verbose', true);
%
% See also
% --------
% loadDeltaG

p=parseRAVENargs(varargin, {'metFile',''; 'rxnFile',''; 'delimiter','auto'; 'verbose',false});

saveField(model, 'metDeltaG', model.mets, p.metFile, p.delimiter, p.verbose);
saveField(model, 'rxnDeltaG', model.rxns, p.rxnFile, p.delimiter, p.verbose);
end

function saveField(model, fieldname, ids, path, delimiter, verbose)
if isempty(path); return; end
if ~isfield(model, fieldname)
    if verbose
        fprintf('No %s field found, %s will not be changed.\n', fieldname, path);
    end
else
    G=table(ids(:), model.(fieldname)(:), 'VariableNames',{'id','deltaG'});
    writetable(G, path, 'FileType','text', 'Delimiter',fileDelimiter(path,delimiter));
    if verbose
        fprintf('Wrote %s\n', path);
    end
end
end

function delimiter=fileDelimiter(path, delimiter)
if strcmp(delimiter,'auto')
    [~,~,ext]=fileparts(path);
    if strcmpi(ext,'.csv')
        delimiter=',';
    else
        delimiter='\t';
    end
end
end
