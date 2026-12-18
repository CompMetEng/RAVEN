function writeLipidConfig(config, configYml)
% writeLipidConfig  Write the lipids: section into a config.yml and the tables beside it.
%
% The section replaces an existing lipids: section of the file in place, and is appended when
% there is none. Every other line of the file, such as the lipid_conversion: section, stays
% as it is. Every string of the section is written in double quotes, so that a reader that
% resolves plain scalars (a chain label such as 16:0, an id such as 1e5) keeps it as text.
% The tables are written as tab-delimited files, with a field quoted as the csv module of
% Python quotes it. The Python counterpart is raven_toolbox.lipids.write_config.
%
% Parameters
% ----------
% config : struct
%     lipid config, as readLipidConfig returns it.
% configYml : char
%     path to config.yml. The folder for the tables is config.tables, relative to the folder
%     of config.yml.
%
% See also
% --------
% readLipidConfig, unslimer

lines = {'lipids:'};
lines{end+1} = ['  tables: ' q(config.tables)];
lines{end+1} = ['  default_condition: ' q(config.defaultCondition)];
lines{end+1} = ['  pooled_biomass_rxn: ' q(config.pooledBiomassRxn)];
lines{end+1} = '  slime_layer:';
for key = {'backbone_rxn', 'chain_rxn', 'merge_rxn', 'backbone_exchange', 'chain_exchange', ...
        'backbone_met', 'chain_met', 'lipid_met'}
    if isfield(config.slimeLayer, key{1})
        lines{end+1} = ['    ' key{1} ': ' q(config.slimeLayer.(key{1}))]; %#ok<AGROW>
    end
end
lines{end+1} = '  chains:';
for i = 1:numel(config.chains)
    c = config.chains(i);
    lines{end+1} = ['    - label: ' q(c.label)]; %#ok<AGROW>
    lines{end+1} = ['      formula: ' q(c.formula)]; %#ok<AGROW>
    lines{end+1} = ['      chain_met: ' q(c.chainMet)]; %#ok<AGROW>
    lines{end+1} = ['      acyl_coa: ' flow(c.acylCoa)]; %#ok<AGROW>
    lines{end+1} = ['      fatty_acid: ' flow(c.fattyAcid)]; %#ok<AGROW>
    if ~isempty(c.code)
        lines{end+1} = ['      code: ' q(c.code)]; %#ok<AGROW>
    end
end
if isempty(config.chains)
    lines{end} = '  chains: []';
end
if isempty(config.excludedClasses)
    lines{end+1} = '  excluded_classes: []';
else
    lines{end+1} = '  excluded_classes:';
    for i = 1:numel(config.excludedClasses)
        lines{end+1} = ['    - ' q(config.excludedClasses{i})]; %#ok<AGROW>
    end
end
if isempty(config.pools)
    lines{end+1} = '  pools: {}';
else
    lines{end+1} = '  pools:';
    kinds = unique({config.pools.kind});
    for k = 1:numel(kinds)
        lines{end+1} = ['    ' kinds{k} ':']; %#ok<AGROW>
        pools = config.pools(strcmp({config.pools.kind}, kinds{k}));
        [~, order] = sort({pools.comp});
        for p = pools(order)
            lines{end+1} = sprintf('      %s: {met: %s, rxn: %s}', p.comp, q(p.met), q(p.rxn)); %#ok<AGROW>
        end
    end
end
section = [strjoin(lines, newline) newline];

% replace the section in place
text = '';
if isfile(configYml)
    text = fileread(configYml, 'Encoding', 'UTF-8');
end
existing = splitlines(string(text));
existing = cellstr(existing);
if ~isempty(existing) && isempty(existing{end})
    existing(end) = [];
end
first = find(strcmp(existing, 'lipids:') | startsWith(existing, 'lipids:'), 1);
if isempty(first)
    kept = existing;
    out = strjoin([kept(:); strsplit(strtrim(section), newline)'], newline);
else
    last = first;
    for i = first+1:numel(existing)
        l = existing{i};
        if ~isempty(strtrim(l)) && ~isspace(l(1)) && l(1) ~= '#'
            break;
        end
        last = i;
    end
    out = strjoin([existing(1:first-1); strsplit(strtrim(section), newline)'; existing(last+1:end)], newline);
end
[folder, ~] = fileparts(configYml);
if ~isempty(folder) && ~isfolder(folder)
    mkdir(folder);
end
writeText(configYml, [out newline]);

tables = fullfile(folder, config.tables);
if ~isfolder(tables)
    mkdir(tables);
end
c = @(s, name) column(s, name);
cls = config.classes;
writeTsv(fullfile(tables, 'classes.tsv'), ...
    {'class', 'positions', 'name_style', 'formula', 'split_comp', 'backbone_met', ...
     'backbone_formula', 'transport_rxn', 'biomass_met'}, ...
    [c(cls, 'name'), cellfun(@(x) sprintf('%d', x), num2cell([cls.positions]'), 'UniformOutput', false), ...
    c(cls, 'nameStyle'), c(cls, 'formula'), c(cls, 'splitComp'), c(cls, 'backboneMet'), ...
    c(cls, 'backboneFormula'), c(cls, 'transportRxn'), c(cls, 'biomassMet')]);
sp = config.species;
chainTexts = cell(numel(sp), 1);
for i = 1:numel(sp)
    chainTexts{i} = strjoin(sp(i).chains, ';');
end
writeTsv(fullfile(tables, 'species.tsv'), ...
    {'class', 'comp', 'chains', 'parent_met', 'met_id', 'name', 'formula', 'split_rxn_id'}, ...
    [c(sp, 'lipidClass'), c(sp, 'comp'), chainTexts, c(sp, 'parentMet'), c(sp, 'metId'), ...
    c(sp, 'name'), c(sp, 'formula'), c(sp, 'splitRxnId')]);
rx = config.reactions;
writeTsv(fullfile(tables, 'reactions.tsv'), ...
    {'parent_rxn', 'chains', 'rxn_id', 'name', 'gpr', 'note', 'participants'}, ...
    [c(rx, 'parentRxn'), c(rx, 'chains'), c(rx, 'rxnId'), c(rx, 'name'), c(rx, 'gpr'), c(rx, 'note'), ...
    c(rx, 'participants')]);
ex = config.exceptions;
writeTsv(fullfile(tables, 'exceptions.tsv'), {'parent_rxn', 'action', 'mapping'}, ...
    [c(ex, 'parentRxn'), c(ex, 'action'), c(ex, 'mapping')]);
un = config.unexpanded;
writeTsv(fullfile(tables, 'unexpanded.tsv'), {'class', 'comp', 'met'}, ...
    [c(un, 'lipidClass'), c(un, 'comp'), c(un, 'met')]);
writeAbundance(fullfile(tables, 'class_abundance.tsv'), 'class', config.classAbundance);
writeAbundance(fullfile(tables, 'chain_abundance.tsv'), 'chain', config.chainAbundance);
end

function out = column(s, name)
% the values of one field of a struct array as a column cell; empty when there are none
if isempty(s)
    out = cell(0, 1);
elseif ~isfield(s, name)
    out = repmat({''}, numel(s), 1);
else
    out = {s.(name)}';
end
end

function s = q(text)
% a double-quoted YAML string
text = strrep(strrep(char(text), '\', '\\'), '"', '\"');
s = ['"' text '"'];
end

function s = flow(items)
if isempty(items)
    s = '[]';
else
    s = ['[' strjoin(cellfun(@q, items(:)', 'UniformOutput', false), ', ') ']'];
end
end

function writeTsv(path, header, rows)
cells = [header; rows];
if isempty(rows)
    cells = header;
end
lines = cell(size(cells, 1), 1);
for i = 1:size(cells, 1)
    lines{i} = strjoin(cellfun(@field, cells(i, :), 'UniformOutput', false), sprintf('\t'));
end
writeText(path, [strjoin(lines, newline) newline]);
end

function f = field(value)
f = char(value);
if any(f == sprintf('\t')) || any(f == '"') || any(f == newline) || any(f == sprintf('\r'))
    f = ['"' strrep(f, '"', '""') '"'];
end
end

function writeAbundance(path, label, values)
if isempty(values)
    keys = {};
    conditions = {};
else
    keys = unique({values.key}, 'stable');
    conditions = sort(unique({values.condition}));
end
cells = cell(numel(keys), 1 + numel(conditions));
for i = 1:numel(keys)
    cells{i, 1} = keys{i};
    for j = 1:numel(conditions)
        k = find(strcmp({values.key}, keys{i}) & strcmp({values.condition}, conditions{j}), 1);
        if isempty(k)
            cells{i, j+1} = '';
        else
            cells{i, j+1} = shortest(values(k).value);
        end
    end
end
writeTsv(path, [{label}, conditions], cells);
end

function s = shortest(x)
% the shortest text that reads back as the same double
for digits = 1:17
    s = sprintf('%.*g', digits, x);
    if str2double(s) == x
        return;
    end
end
end

function writeText(path, text)
fid = fopen(path, 'w', 'n', 'UTF-8');
if fid < 0
    error('writeLipidConfig:cannotWrite', 'cannot write %s', path);
end
fwrite(fid, unicode2native(text, 'UTF-8'), 'uint8');
fclose(fid);
end
