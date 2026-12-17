function config = readLipidConfig(configYml)
% readLipidConfig  Read the lipids: section of a config.yml and the tables it references.
%
% The config describes how a pooled lipid model (one metabolite per lipid class) maps to
% the SLIME model (one metabolite per chain combination): the chains, the lipid classes and
% their species, the chain-specific reactions, the pools of acyl-CoA and fatty acid
% metabolites and the measured class and chain abundances per condition. The Python
% counterpart is raven_toolbox.lipids.read_config.
%
% Parameters
% ----------
% configYml : char
%     path to config.yml. The tables are read from the folder that its tables: entry names,
%     relative to the folder of config.yml.
%
% Returns
% -------
% config : struct
%     struct with the fields
%
%     - tables, defaultCondition, pooledBiomassRxn : char.
%     - slimeLayer : struct with the ids of the backbone_rxn, chain_rxn, merge_rxn,
%       backbone_exchange, chain_exchange, backbone_met, chain_met and lipid_met.
%     - chains : struct array with label, formula, chainMet, acylCoa (cell), fattyAcid (cell)
%       and code.
%     - excludedClasses : cell of class names.
%     - pools : struct array with kind, comp, met and rxn.
%     - classes : struct array with name, positions (double), nameStyle, formula, splitComp,
%       backboneMet, backboneFormula, transportRxn and biomassMet.
%     - species : struct array with lipidClass, comp, chains (cell, '' for an unoccupied
%       position), parentMet, metId, name, formula and splitRxnId.
%     - reactions : struct array with parentRxn, chains (char, as in the table), rxnId,
%       name, gpr and note.
%     - exceptions : struct array with parentRxn, action and mapping.
%     - unexpanded : struct array with lipidClass, comp and met.
%     - classAbundance, chainAbundance : struct array with key (class or chain label),
%       condition (char) and value (double), one element per value in the table.
%
% Examples
% --------
%     config = readLipidConfig('data/yeastgem/config.yml');
%
% See also
% --------
% readLipidProfile, parseYAML

doc = parseYAML(configYml);
if ~isfield(doc, 'lipids')
    error('readLipidConfig:noSection', '%s has no lipids: section', configYml);
end
section = doc.lipids;
config.tables = optionalChar(section, 'tables', 'lipids/');
config.defaultCondition = optionalChar(section, 'default_condition', 'REF');
config.pooledBiomassRxn = optionalChar(section, 'pooled_biomass_rxn', '');
config.slimeLayer = struct();
if isfield(section, 'slime_layer') && isstruct(section.slime_layer)
    config.slimeLayer = section.slime_layer;
end

config.chains = struct('label', {}, 'formula', {}, 'chainMet', {}, 'acylCoa', {}, ...
    'fattyAcid', {}, 'code', {});
if isfield(section, 'chains')
    entries = asCell(section.chains);
    for i = 1:numel(entries)
        c = entries{i};
        config.chains(i).label = optionalChar(c, 'label', '');
        config.chains(i).formula = optionalChar(c, 'formula', '');
        config.chains(i).chainMet = optionalChar(c, 'chain_met', '');
        config.chains(i).acylCoa = asCellStr(c, 'acyl_coa');
        config.chains(i).fattyAcid = asCellStr(c, 'fatty_acid');
        config.chains(i).code = optionalChar(c, 'code', '');
    end
end
config.excludedClasses = asCellStr(section, 'excluded_classes');

config.pools = struct('kind', {}, 'comp', {}, 'met', {}, 'rxn', {});
if isfield(section, 'pools') && isstruct(section.pools)
    kinds = fieldnames(section.pools);
    for k = 1:numel(kinds)
        byComp = section.pools.(kinds{k});
        comps = fieldnames(byComp);
        for j = 1:numel(comps)
            config.pools(end+1) = struct('kind', kinds{k}, 'comp', comps{j}, ...
                'met', byComp.(comps{j}).met, 'rxn', byComp.(comps{j}).rxn); %#ok<AGROW>
        end
    end
end

tables = fullfile(fileparts(configYml), config.tables);
config.classes = renameRows(readTsv(fullfile(tables, 'classes.tsv')), ...
    {'class', 'positions', 'name_style', 'formula', 'split_comp', 'backbone_met', ...
     'backbone_formula', 'transport_rxn', 'biomass_met'}, ...
    {'name', 'positions', 'nameStyle', 'formula', 'splitComp', 'backboneMet', ...
     'backboneFormula', 'transportRxn', 'biomassMet'});
for i = 1:numel(config.classes)
    config.classes(i).positions = str2double(config.classes(i).positions);
    if isnan(config.classes(i).positions)
        config.classes(i).positions = 0;
    end
end
config.species = renameRows(readTsv(fullfile(tables, 'species.tsv')), ...
    {'class', 'comp', 'chains', 'parent_met', 'met_id', 'name', 'formula', 'split_rxn_id'}, ...
    {'lipidClass', 'comp', 'chains', 'parentMet', 'metId', 'name', 'formula', 'splitRxnId'});
for i = 1:numel(config.species)
    config.species(i).chains = chainsFromText(config.species(i).chains);
end
config.reactions = renameRows(readTsv(fullfile(tables, 'reactions.tsv')), ...
    {'parent_rxn', 'chains', 'rxn_id', 'name', 'gpr', 'note'}, ...
    {'parentRxn', 'chains', 'rxnId', 'name', 'gpr', 'note'});
config.exceptions = renameRows(readTsv(fullfile(tables, 'exceptions.tsv')), ...
    {'parent_rxn', 'action', 'mapping'}, {'parentRxn', 'action', 'mapping'});
config.unexpanded = renameRows(readTsv(fullfile(tables, 'unexpanded.tsv')), ...
    {'class', 'comp', 'met'}, {'lipidClass', 'comp', 'met'});
config.classAbundance = readAbundance(fullfile(tables, 'class_abundance.tsv'), 'class');
config.chainAbundance = readAbundance(fullfile(tables, 'chain_abundance.tsv'), 'chain');
end

function value = optionalChar(s, field, default)
if isstruct(s) && isfield(s, field) && ~isempty(s.(field))
    value = char(string(s.(field)));
else
    value = default;
end
end

function out = asCell(value)
if iscell(value)
    out = value(:)';
elseif isempty(value)
    out = {};
else
    out = {value};
end
end

function out = asCellStr(s, field)
% A list in the YAML as a cell row of char; absent or empty gives {}.
out = {};
if isstruct(s) && isfield(s, field) && ~isempty(s.(field))
    out = cellfun(@(x) char(string(x)), asCell(s.(field)), 'UniformOutput', false);
end
end

function out = renameRows(rows, oldNames, newNames)
% Struct array with the columns oldNames of the table under the names newNames.
% A column that the table lacks is ''; an empty table gives an empty struct array.
args = [newNames; repmat({{}}, 1, numel(newNames))];
out = struct(args{:});
for i = 1:numel(rows)
    for j = 1:numel(oldNames)
        if isfield(rows, oldNames{j})
            out(i).(newNames{j}) = rows(i).(oldNames{j});
        else
            out(i).(newNames{j}) = '';
        end
    end
end
end

function out = readAbundance(filename, keyColumn)
out = struct('key', {}, 'condition', {}, 'value', {});
rows = readTsv(filename);
if isempty(rows)
    return;
end
columns = setdiff(fieldnames(rows), {keyColumn}, 'stable');
for i = 1:numel(rows)
    for j = 1:numel(columns)
        text = rows(i).(columns{j});
        if ~isempty(text)
            out(end+1) = struct('key', rows(i).(keyColumn), ...
                'condition', columns{j}, 'value', str2double(text)); %#ok<AGROW>
        end
    end
end
end
