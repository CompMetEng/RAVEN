function model = loadDeltaG(model, varargin)
% loadDeltaG  Load metDeltaG and rxnDeltaG from tab-delimited or CSV files.
%
% Each file is a table with a header row and two columns: identifier,
% deltaG. The column names do not matter. On load, rows whose identifier is
% not in the model are skipped without a message, and every matched value is
% stored as it appears in the file, including yeast-GEM's "no measurement"
% placeholder (10000000.0). The function does not interpret values, so a
% value that is to be treated as absent has to be filtered after loading. An
% empty string ('') for metFile or rxnFile skips that side.
%
% The delimiter is a tab by default (tab-separated files, .tsv) and a comma
% for a file with the extension .csv. Set delimiter to read any other file.
%
% Parameters
% ----------
% model : struct
%     a model structure.
%
% Name-Value Arguments
% --------------------
% metFile : char
%     path to the metabolite deltaG file, or '' to skip (default '').
% rxnFile : char
%     path to the reaction deltaG file, or '' to skip (default '').
% delimiter : char
%     the delimiter of the files, for example '\t' or ','. 'auto' takes a
%     comma for the extension .csv and a tab for any other (default 'auto').
%
% Returns
% -------
% model : struct
%     model structure. The metDeltaG field is set only if metFile is given
%     and the rxnDeltaG field only if rxnFile is given.
%
% Examples
% --------
%     model = loadDeltaG(model, 'data/met_dG.tsv', 'data/rxn_dG.tsv');
%     model = loadDeltaG(model, 'metFile', 'data/met_dG.csv');
%
% See also
% --------
% saveDeltaG

p=parseRAVENargs(varargin, {'metFile',''; 'rxnFile',''; 'delimiter','auto'});

model=loadField(model, 'metDeltaG', model.mets, p.metFile, p.delimiter);
model=loadField(model, 'rxnDeltaG', model.rxns, p.rxnFile, p.delimiter);
end

function model=loadField(model, fieldname, ids, path, delimiter)
if isempty(path); return; end
if isfield(model, fieldname)
    disp(['Existing ' fieldname ' field will be overwritten.'])
else
    model.(fieldname)=nan(numel(ids),1);
end
opts=detectImportOptions(path, 'FileType','text', ...
    'Delimiter',fileDelimiter(path,delimiter), 'VariableNamingRule','preserve');
%Identifiers that look like numbers stay text
opts=setvartype(opts, 1, 'char');
opts=setvartype(opts, 2, 'double');
G=readtable(path, opts);
values=G.(G.Properties.VariableNames{2});
[a, b]=ismember(ids, G.(G.Properties.VariableNames{1}));
model.(fieldname)(a)=values(b(a));
if any(~a)
    fprintf(['Not all identifiers are matched to %s; the latter\n' ...
             'file might have to be supplemented with deltaG values for new entries.\n'], ...
             path);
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
