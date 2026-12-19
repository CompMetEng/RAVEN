function [model, config] = unslimer(model, profile, varargin)
% unslimer  Convert a SLIME model into a pooled lipid model and a lipid config.
%
% Each chain-specific lipid species is replaced by the metabolite of its class, the acyl-CoA
% and fatty acid chains by pool metabolites, and the chain-specific reactions that become
% identical are merged into one reaction. The SLIME pseudoreactions are removed and the lipid
% pseudoreaction is rewritten for the pooled classes. The conventions of the SLIME model
% (ids of the pseudoreactions, chain names, classes that stay chain-specific) come from the
% profile. The config that slimer needs to expand the pooled model again is returned, with the
% reactions that the balance of the chains alone does not expand as the SLIME model has them.
% The Python counterpart is raven_toolbox.lipids.unslimer.
%
% unslimer is meant to be run once, to derive the pooled model and the config from a SLIME model.
% The conversion is not reproducible in every case: expanding the result again with slimer gives
% back the SLIME model only where the chain balance and the rows of the exceptions table decide
% every expansion. Where a SLIME model has reactions that the balance cannot tell apart and that
% no exception covers, reactions with different names can collapse into one pooled reaction, and
% unslimer stops with an error that lists them.
%
% Parameters
% ----------
% model : struct
%     SLIME model.
% profile : struct
%     profile from readLipidProfile.
% condition : char, optional
%     name of the condition that the abundances of the SLIME model belong to (default 'REF').
%
% Name-Value Arguments
% --------------------
% verbose : logical
%     true to print a summary (default true).
%
% Returns
% -------
% model : struct
%     the pooled model.
% config : struct
%     lipid config as readLipidConfig returns it; writeLipidConfig writes it.
%
% Examples
% --------
%     profile = readLipidProfile('data/yeastgem/config.yml');
%     [pooledModel, config] = unslimer(slimeModel, profile, 'REF');
%     writeLipidConfig(config, 'data/yeastgem/config.yml');
%
% See also
% --------
% slimer, readLipidProfile, writeLipidConfig

condition = 'REF';
if ~isempty(varargin) && (ischar(varargin{1}) || isstring(varargin{1})) ...
        && ~ismember(char(varargin{1}), {'verbose'})
    condition = char(varargin{1});
    varargin(1) = [];
end
p = parseRAVENargs(varargin, {'verbose', true});
report = @(varargin) printLog(p.verbose, varargin{:});

layer = profile.slimeLayer;
faClass = 'fatty acid';
absent = [setdiff({layer.backbone_rxn, layer.chain_rxn, layer.merge_rxn, layer.backbone_exchange, ...
    layer.chain_exchange}, model.rxns), setdiff({layer.lipid_met}, model.mets)];
if ~isempty(absent)
    error('unslimer:missingLayer', ['the model lacks %s of the SLIME layer in the profile; ' ...
        'is it a SLIME model?'], strjoin(absent, ', '));
end
nextId = nextNumericIds(model);
if ~isfield(model, 'grRules')
    model.grRules = repmat({''}, numel(model.rxns), 1);
    model.genes = cell(0, 1);
    model.rxnGeneMat = sparse(numel(model.rxns), 0);
end
report('Input: %d reactions, %d metabolites\n', numel(model.rxns), numel(model.mets));

inv = readInventory(model, profile);
total = 0;
for i = 1:numel(inv.chains)
    total = total + inv.chainMolar(i);
end
fraction = inv.chainMolar / total;
nSplit = nnz(~cellfun(@isempty, {inv.species.splitRxnId}));
report('  %d lipid classes, %d species, %d split reactions on the biomass path\n', ...
    numel(inv.classes), numel(inv.species), nSplit);

% --- abundances, read before the SLIME layer is removed ----------------------------------------
rxnIdx = indexMap(model.rxns);
metIdx = indexMap(model.mets);
jBackbone = rxnIdx(layer.backbone_rxn);
jChain = rxnIdx(layer.chain_rxn);
bioMetOfClass = containers.Map('KeyType', 'char', 'ValueType', 'char');
for i = 1:numel(inv.classes)
    if ~isempty(inv.classes(i).biomassMet)
        bioMetOfClass(inv.classes(i).biomassMet) = inv.classes(i).name;
    end
end
classAbundance = struct('key', {}, 'condition', {}, 'value', {});
plainBiomass = struct('name', {}, 'met', {});
col = model.S(:, jBackbone);
for k = find(col < 0)'
    if isKey(bioMetOfClass, model.mets{k})
        classAbundance(end+1) = struct('key', bioMetOfClass(model.mets{k}), ...
            'condition', condition, 'value', -full(col(k))); %#ok<AGROW>
    else
        % a real metabolite in mmol; its abundance is the mass this coefficient makes
        mass = formulaMass(formulaCounts(model.metFormulas{k}));
        classAbundance(end+1) = struct('key', model.metNames{k}, 'condition', condition, ...
            'value', -full(col(k)) * mass / 1000); %#ok<AGROW>
        plainBiomass(end+1) = struct('name', model.metNames{k}, 'met', model.mets{k}); %#ok<AGROW>
    end
end
chainAbundance = struct('key', {}, 'condition', {}, 'value', {});
for i = 1:numel(inv.chains)
    chainAbundance(end+1) = struct('key', inv.chains(i).label, 'condition', condition, ...
        'value', -full(model.S(metIdx(inv.chains(i).chainMet), jChain))); %#ok<AGROW>
end

% --- class metabolites --------------------------------------------------------------------------
isSplitRxn = contains(model.rxnNames, 'SLIME rxn');
slimeRxnIds = model.rxns(isSplitRxn);
layerRxnIds = {layer.backbone_rxn, layer.chain_rxn, layer.merge_rxn, layer.backbone_exchange, ...
    layer.chain_exchange};
transports = {inv.classes.transportRxn};
transports = transports(~cellfun(@isempty, transports));
layerValues = struct2cell(layer)';
isBackboneName = endsWith(model.metNames, ' backbone');
isBackbone = isBackboneName & ~ismember(model.mets, layerValues);
backboneMets = model.mets(isBackbone);
classNames = {inv.classes.name};
kept = struct('cls', {}, 'comp', {}, 'id', {});
setKept = @keepBackbone;
for i = 1:numel(inv.classes)
    c = inv.classes(i);
    if ~isempty(c.backboneMet)
        kept = setKept(kept, c.name, compOf(model, c.backboneMet), c.backboneMet, true);
        kept = setKept(kept, c.name, compOf(model, c.biomassMet), c.biomassMet, true);
    end
end
excludedRxns = [slimeRxnIds(:); layerRxnIds(:); transports(:)];
backboneNameOf = @(id) model.metNames{metIdx(id)}(1:end-numel(' backbone'));
for b = 1:numel(backboneMets)
    id = backboneMets{b};
    cls = backboneNameOf(id);
    rxns = find(model.S(metIdx(id), :) ~= 0);
    others = false;
    for j = rxns
        if ismember(model.rxns{j}, excludedRxns)
            continue;
        end
        mets = find(model.S(:, j) ~= 0);
        if all(isBackboneName(mets))
            continue;
        end
        others = true;
        break;
    end
    if others && ismember(cls, classNames)
        kept = setKept(kept, cls, compOf(model, id), id, false);
    end
end

species = inv.species;
nonFa = ~strcmp({species.lipidClass}, faClass);
neededKeys = [strcat({species(nonFa).lipidClass}, char(1), {species(nonFa).comp}), ...
    strcat({kept.cls}, char(1), {kept.comp})];
neededKeys = sort(unique(neededKeys));
neededPairs = cellfun(@(t) strsplit(t, char(1), 'CollapseDelimiters', false), neededKeys, ...
    'UniformOutput', false);

% most common charge per class (first seen wins a tie)
charge = containers.Map('KeyType', 'char', 'ValueType', 'any');
for i = 1:numel(species)
    cls = species(i).lipidClass;
    list = zeros(0, 2);
    if isKey(charge, cls)
        list = charge(cls);
    end
    charge(cls) = countValue(list, model.metCharges(metIdx(species(i).metId)));
end

speciesPlaces = unique(strcat({species(nonFa).lipidClass}, char(1), {species(nonFa).comp}));
unexpanded = struct('lipidClass', {}, 'comp', {}, 'met', {});
[~, order] = sortrows([{kept.cls}', {kept.comp}', {kept.id}']);
for k = order'
    c = inv.classes(strcmp(classNames, kept(k).cls));
    key = [kept(k).cls char(1) kept(k).comp];
    if ~ismember(key, speciesPlaces) && ~ismember(kept(k).id, {c.backboneMet, c.biomassMet})
        unexpanded(end+1) = struct('lipidClass', kept(k).cls, 'comp', kept(k).comp, ...
            'met', kept(k).id); %#ok<AGROW>
        if isempty(c.backboneFormula)
            inv.classes(strcmp(classNames, kept(k).cls)).backboneFormula = ...
                model.metFormulas{metIdx(kept(k).id)};
        end
    end
end

% a class metabolite that slimer left in place, because a skipped reaction still uses it, is the
% class metabolite of its compartment already
leftPooled = containers.Map('KeyType', 'char', 'ValueType', 'char');
isOutside = ~ismember(model.rxns, [slimeRxnIds(:); layerRxnIds(:)]);
for i = find(ismember(model.metNames, classNames))'
    id = model.mets{i};
    if ismember(id, [{species.metId}, {kept.id}, layerValues]) || ~any(model.S(i, isOutside))
        continue;
    end
    key = [model.metNames{i} char(1) compOf(model, id)];
    if ~isKey(leftPooled, key)
        leftPooled(key) = id;
    end
end

classMet = containers.Map('KeyType', 'char', 'ValueType', 'char');   % class|comp -> id
newMets = struct('mets', {{}}, 'metNames', {{}}, 'compartments', {{}}, 'metFormulas', {{}}, ...
    'metCharges', []);
for k = 1:numel(neededPairs)
    cls = neededPairs{k}{1};
    comp = neededPairs{k}{2};
    c = inv.classes(strcmp(classNames, cls));
    row = find(strcmp({kept.cls}, cls) & strcmp({kept.comp}, comp), 1);
    z = mostCommon(charge(cls));
    if isempty(row) && isKey(leftPooled, [cls char(1) comp])
        id = leftPooled([cls char(1) comp]);
        j = metIdx(id);
        model.metFormulas{j} = c.formula;
        model.metCharges(j) = z;
    elseif isempty(row)
        [id, nextId] = takeId(nextId, 's');
        newMets.mets{end+1, 1} = id;
        newMets.metNames{end+1, 1} = cls;
        newMets.compartments{end+1, 1} = comp;
        newMets.metFormulas{end+1, 1} = c.formula;
        newMets.metCharges(end+1, 1) = z;
    else
        id = kept(row).id;
        j = metIdx(id);
        model.metNames{j} = cls;
        model.metFormulas{j} = c.formula;
        model.metCharges(j) = z;
    end
    classMet([cls char(1) comp]) = id;
end
model = addNamedMets(model, newMets);
metIdx = indexMap(model.mets);
for i = 1:numel(species)
    if ~strcmp(species(i).lipidClass, faClass)
        species(i).parentMet = classMet([species(i).lipidClass char(1) species(i).comp]);
    end
end
report('  %d class metabolites, %d with the id of the backbone they replace\n', ...
    numel(neededPairs), numel(unique({kept.id})));

% --- pools --------------------------------------------------------------------------------------
speciesIds = {species.metId};
collapseFrom = speciesIds(nonFa);
collapseTo = {species(nonFa).parentMet};
for k = 1:numel(kept)
    if ~ismember(kept(k).id, collapseFrom)
        collapseFrom{end+1} = kept(k).id; %#ok<AGROW>
        collapseTo{end+1} = classMet([kept(k).cls char(1) kept(k).comp]); %#ok<AGROW>
    end
end
collapse = containers.Map(collapseFrom, collapseTo);
coaLabel = containers.Map('KeyType', 'char', 'ValueType', 'char');
faLabel = containers.Map('KeyType', 'char', 'ValueType', 'char');
for i = 1:numel(inv.chains)
    for m = inv.chains(i).acylCoa
        coaLabel(m{1}) = inv.chains(i).label;
    end
    for m = inv.chains(i).fattyAcid
        faLabel(m{1}) = inv.chains(i).label;
    end
end

excludedFromLipid = [slimeRxnIds(:); layerRxnIds(:)];
inCollapse = ismember(model.mets, collapseFrom);
usesCollapse = full(any(model.S(inCollapse, :) ~= 0, 1))';
lipidIdx = find(usesCollapse & ~ismember(model.rxns, excludedFromLipid))';
lipidRxnIds = model.rxns(lipidIdx);

% pooled metabolites by kind and compartment: labels and ids in order of first use
kinds = {'acyl_coa', 'fatty_acid'};
labelMaps = {coaLabel, faLabel};
pooled = struct('acyl_coa', containers.Map(), 'fatty_acid', containers.Map());
for kk = 1:2
    labels = labelMaps{kk};
    for j = lipidIdx
        for k = find(model.S(:, j) ~= 0)'
            if isKey(labels, model.mets{k})
                comp = model.comps{model.metComps(k)};
                entry = struct('labels', {{}}, 'ids', {{}});
                if isKey(pooled.(kinds{kk}), comp)
                    entry = pooled.(kinds{kk})(comp);
                end
                [entry.labels, entry.ids] = setEntry(entry.labels, entry.ids, labels(model.mets{k}), model.mets{k});
                pooled.(kinds{kk})(comp) = entry;
            end
        end
    end
end

faIdx = find(strcmp(classNames, faClass), 1);
pools = struct('kind', {}, 'comp', {}, 'met', {}, 'rxn', {});
template = struct('acyl_coa', {{'acyl-CoA', 'acyl-CoA pool'}}, 'fatty_acid', {{'fatty acid', 'fatty acid pool'}});
% a pool metabolite that slimer left in place, because a skipped reaction still uses it, is the pool
% metabolite of its compartment already
leftPools = containers.Map('KeyType', 'char', 'ValueType', 'char');
isOutside = ~ismember(model.rxns, [slimeRxnIds(:); layerRxnIds(:)]);
poolNames = {template.acyl_coa{1}, template.fatty_acid{1}};
for i = find(ismember(model.metNames, poolNames))'
    id = model.mets{i};
    if ismember(id, [coaLabel.keys, faLabel.keys, {species.metId}, {kept.id}, layerValues]) ...
            || ~any(model.S(i, isOutside))
        continue;
    end
    key = [model.metNames{i} char(1) compOf(model, id)];
    if ~isKey(leftPools, key)
        leftPools(key) = id;
    end
end
metEdits = struct('id', {}, 'name', {}, 'formula', {}, 'charge', {});
newPoolMets = struct('mets', {{}}, 'metNames', {{}}, 'compartments', {{}}, 'metFormulas', {{}}, ...
    'metCharges', []);
poolRxns = struct('id', {}, 'name', {}, 'mets', {}, 'coeffs', {});
compName = containers.Map(model.comps, model.comps);
if isfield(model, 'compNames') && numel(model.compNames) == numel(model.comps)
    compName = containers.Map(model.comps, model.compNames);
end
for kk = 1:2
    kind = kinds{kk};
    membersByComp = containers.Map(pooled.(kind).keys, pooled.(kind).values);
    if strcmp(kind, 'fatty_acid') && ~isempty(faIdx)
        if ~isKey(membersByComp, 'c')
            membersByComp('c') = struct('labels', {{}}, 'ids', {{}});
        end
        entry = membersByComp('c');
        for i = 1:numel(inv.chains)
            for m = inv.chains(i).fattyAcid
                if strcmp(compOf(model, m{1}), 'c')
                    [entry.labels, entry.ids] = setEntry(entry.labels, entry.ids, ...
                        inv.chains(i).label, m{1}, false);
                end
            end
        end
        membersByComp('c') = entry;
        if isKey(pooled.fatty_acid, 'c')
            pooled.fatty_acid('c') = entry;
        end
    end
    comps = sort(membersByComp.keys);
    poolMet = containers.Map();
    for c = 1:numel(comps)
        comp = comps{c};
        entry = membersByComp(comp);
        exampleId = entry.ids{1};
        example = metIdx(exampleId);
        if isKey(coaLabel, exampleId)
            exLabel = coaLabel(exampleId);
        else
            exLabel = faLabel(exampleId);
        end
        generic = formulaChains(model.metFormulas{example}, {exLabel}, 'generic');
        if strcmp(kind, 'fatty_acid') && ~isempty(faIdx) && strcmp(comp, 'c')
            id = inv.classes(faIdx).biomassMet;
            metEdits(end+1) = struct('id', id, 'name', template.(kind){1}, 'formula', generic, ...
                'charge', model.metCharges(example)); %#ok<AGROW>
        elseif isKey(leftPools, [template.(kind){1} char(1) comp])
            id = leftPools([template.(kind){1} char(1) comp]);
            metEdits(end+1) = struct('id', id, 'name', template.(kind){1}, 'formula', generic, ...
                'charge', model.metCharges(example)); %#ok<AGROW>
        else
            [id, nextId] = takeId(nextId, 's');
            newPoolMets.mets{end+1, 1} = id;
            newPoolMets.metNames{end+1, 1} = template.(kind){1};
            newPoolMets.compartments{end+1, 1} = comp;
            newPoolMets.metFormulas{end+1, 1} = generic;
            newPoolMets.metCharges(end+1, 1) = model.metCharges(example);
        end
        poolMet(comp) = id;
        if strcmp(kind, 'fatty_acid')
            classMet([faClass char(1) comp]) = id;
        end
    end
    for c = 1:numel(comps)
        comp = comps{c};
        entry = membersByComp(comp);
        [lab, order] = sort(entry.labels);
        ids = entry.ids(order);
        share = zeros(1, numel(lab));
        for i = 1:numel(lab)
            share(i) = fraction(strcmp({inv.chains.label}, lab{i}));
        end
        norm = 0;
        for i = 1:numel(lab)
            norm = norm + share(i);
        end
        [id, nextId] = takeId(nextId, 'r');
        poolRxns(end+1) = struct('id', id, ...
            'name', sprintf('%s, %s', template.(kind){2}, compName(comp)), ...
            'mets', {[ids(:)', {poolMet(comp)}]}, 'coeffs', [-share / norm, 1]); %#ok<AGROW>
        pools(end+1) = struct('kind', kind, 'comp', comp, 'met', poolMet(comp), 'rxn', id); %#ok<AGROW>
        if numel(lab) < numel(inv.chains)
            report('  NOTE: %s in [%s] has only %s; their ratio is renormalised\n', ...
                template.(kind){2}, comp, strjoin(lab, ', '));
        end
    end
end
model = addNamedMets(model, newPoolMets);
for e = metEdits
    j = find(strcmp(model.mets, e.id), 1);
    model.metNames{j} = e.name;
    model.metFormulas{j} = e.formula;
    model.metCharges(j) = e.charge;
end
for i = 1:numel(species)
    if strcmp(species(i).lipidClass, faClass)
        species(i).parentMet = poolMet('c');
    end
end
% poolMet holds the last kind (fatty acid) only, as intended: fatty acid species go to its pool
poolRxnStruct = struct('rxns', {{poolRxns.id}'}, 'rxnNames', {{poolRxns.name}'}, ...
    'mets', {{poolRxns.mets}'}, 'stoichCoeffs', {{poolRxns.coeffs}'}, ...
    'lb', -1000 * ones(numel(poolRxns), 1), 'ub', 1000 * ones(numel(poolRxns), 1));
poolRxnStruct = fillRxnFields(model, poolRxnStruct, numel(poolRxns));
model = addRxns(model, poolRxnStruct);
model = setColumns(model, poolRxnStruct.rxns, poolRxnStruct.mets, poolRxnStruct.stoichCoeffs);
rxnIdx = indexMap(model.rxns);

% --- rewrite the lipid reactions -----------------------------------------------------------------
original = struct('id', lipidRxnIds(:), 'stoichIds', cell(numel(lipidIdx), 1), ...
    'stoichCoeffs', [], 'name', [], 'gpr', [], 'note', []);
poolOf = containers.Map('KeyType', 'char', 'ValueType', 'char');
for kk = 1:2
    labels = labelMaps{kk};
    for id = labels.keys
        comp = compOf(model, id{1});
        poolIdx = find(strcmp({pools.kind}, kinds{kk}) & strcmp({pools.comp}, comp), 1);
        if ~isempty(poolIdx) && isKey(pooled.(kinds{kk}), comp) ...
                && ismember(id{1}, pooled.(kinds{kk})(comp).ids)
            poolOf(id{1}) = pools(poolIdx).met;
        end
    end
end
hasNotes = isfield(model, 'rxnNotes') && numel(model.rxnNotes) == numel(model.rxns);
hasConf = isfield(model, 'rxnConfidenceScores') && numel(model.rxnConfidenceScores) == numel(model.rxns);
newCols = cell(numel(lipidRxnIds), 2);
for n = 1:numel(lipidRxnIds)
    j = rxnIdx(lipidRxnIds{n});
    ks = find(model.S(:, j) ~= 0)';
    original(n).stoichIds = model.mets(ks)';
    original(n).stoichCoeffs = full(model.S(ks, j))';
    original(n).name = model.rxnNames{j};
    original(n).gpr = model.grRules{j};
    original(n).note = '';
    if hasNotes
        original(n).note = model.rxnNotes{j};
    end
    targets = cell(1, numel(ks));
    for q = 1:numel(ks)
        id = model.mets{ks(q)};
        if isKey(collapse, id)
            targets{q} = collapse(id);
        elseif isKey(poolOf, id)
            targets{q} = poolOf(id);
        else
            targets{q} = id;
        end
    end
    [uniqueTargets, ~, g] = unique(targets, 'stable');
    sums = accumarray(g(:), original(n).stoichCoeffs(:))';
    keep = abs(sums) > 1e-12;
    newCols{n, 1} = uniqueTargets(keep);
    newCols{n, 2} = sums(keep);
end
empty = cellfun(@isempty, newCols(:, 1));
if any(empty)
    error('unslimer:emptyReaction', 'reactions empty after collapse: %s', ...
        strjoin(lipidRxnIds(find(empty, 10)), ', '));
end
model = setColumns(model, lipidRxnIds, newCols(:, 1), newCols(:, 2));

% --- remove the SLIME layer ----------------------------------------------------------------------
excludedBackbones = backboneMets(~ismember(backboneMets, collapseFrom));
inMets = ismember(model.mets, [excludedBackbones(:); collapseFrom(:)]);
isExcl = ismember(model.mets, excludedBackbones);
nOther = full(sum(model.S(~inMets, :) ~= 0, 1));
nExcl = full(sum(model.S(isExcl, :) ~= 0, 1));
nAny = full(sum(model.S ~= 0, 1));
blockedIdx = find(nAny > 0 & nOther == 0 & nExcl > 0 & ~ismember(model.rxns', transports));
blockedTransports = model.rxns(blockedIdx);
removed = [sort(slimeRxnIds(:)); blockedTransports(:); {layer.backbone_rxn; layer.chain_rxn; ...
    layer.backbone_exchange; layer.chain_exchange}];
model = removeReactions(model, removed, false, false, false);
report('  removed %d split reactions, %d transports of backbones off the biomass path, and the backbone and chain pseudoreactions\n', ...
    numel(slimeRxnIds), numel(blockedTransports));
rxnIdx = indexMap(model.rxns);
metIdx = indexMap(model.mets);

% --- merge duplicates ----------------------------------------------------------------------------
lookupSpecies = {};
lookupClass = {};
for i = 1:numel(species)
    c = inv.classes(strcmp(classNames, species(i).lipidClass));
    if strcmp(c.nameStyle, 'lookup')
        lookupSpecies{end+1} = model.metNames{metIdx(species(i).metId)}; %#ok<AGROW>
        lookupClass{end+1} = species(i).lipidClass; %#ok<AGROW>
    end
end
[~, order] = sort(-cellfun(@numel, lookupSpecies));
lookupSpecies = lookupSpecies(order);
lookupClass = lookupClass(order);

groupKeys = cell(numel(lipidRxnIds), 1);
for n = 1:numel(lipidRxnIds)
    j = rxnIdx(lipidRxnIds{n});
    ks = find(model.S(:, j) ~= 0)';
    ids = model.mets(ks)';
    coeffs = full(model.S(ks, j))';
    [ids, order] = sort(ids);
    coeffs = coeffs(order);
    parts = cell(1, numel(ids));
    for q = 1:numel(ids)
        parts{q} = sprintf('%s:%s', ids{q}, roundText(coeffs(q)));
    end
    groupKeys{n} = sprintf('%s|%.17g|%.17g', strjoin(parts, ','), model.lb(j), model.ub(j));
end
[~, firstIdx, g] = unique(groupKeys, 'stable');
nGroups = numel(firstIdx);
parentOf = containers.Map('KeyType', 'char', 'ValueType', 'char');
toRemove = {};
survivorUpdates = struct('id', {}, 'name', {}, 'gpr', {}, 'members', {});
mergeNames = profile.mergeNames;
for k = 1:nGroups
    members = lipidRxnIds(g == k);
    members = sort(members(:));
    survivor = members{1};
    memberIdx = cellfun(@(id) find(strcmp({original.id}, id), 1), members);
    names = cell(1, numel(members));
    for q = 1:numel(members)
        nm = regexprep(original(memberIdx(q)).name, '\s*\((?:\d+-)?\d+:\d+(?:[,;|]\s*(?:\d+-)?\d+:\d+)*\)', '');
        nm = strtrim(regexprep(nm, '\s{2,}', ' '));
        for s = 1:numel(lookupSpecies)
            nm = strrep(nm, lookupSpecies{s}, lookupClass{s});
        end
        names{q} = nm;
    end
    names = unique(names);
    merged = mergedName(names, mergeNames);
    if isempty(merged)
        error('unslimer:namesDiffer', ['reactions %s become identical but their names differ: ' ...
            '%s'], strjoin(members', ', '), strjoin(names, ', '));
    end
    if hasConf
        conf = model.rxnConfidenceScores(cellfun(@(id) rxnIdx(id), members));
        if numel(unique(conf(~isnan(conf)))) > 1 || (any(isnan(conf)) && any(~isnan(conf)))
            error('unslimer:confidenceDiffers', ['reactions %s become identical but their ' ...
                'confidence scores differ'], strjoin(members', ', '));
        end
    end
    for q = 1:numel(members)
        parentOf(members{q}) = survivor;
    end
    toRemove = [toRemove; members(2:end)]; %#ok<AGROW>
    survivorUpdates(end+1) = struct('id', survivor, 'name', merged, ...
        'gpr', gprUnion({original(memberIdx).gpr}), 'members', {members}); %#ok<AGROW>
end
for u = survivorUpdates
    j = rxnIdx(u.id);
    model.rxnNames{j} = u.name;
    model.grRules{j} = u.gpr;
    if isfield(model, 'rxnGeneMat') && size(model.rxnGeneMat, 1) == numel(model.rxns)
        rows = cellfun(@(id) rxnIdx(id), u.members);
        model.rxnGeneMat(j, :) = any(model.rxnGeneMat(rows, :), 1);
    end
end
model = removeReactions(model, toRemove, false, false, false);
report('  merged %d lipid reactions into %d\n', numel(lipidRxnIds), nGroups);
rxnIdx = indexMap(model.rxns);
metIdx = indexMap(model.mets);
stoichKeys = cell(nGroups, 1);
survivors = {survivorUpdates.id};
for k = 1:nGroups
    j = rxnIdx(survivors{k});
    ks = find(model.S(:, j) ~= 0)';
    [ids, order] = sort(model.mets(ks)');
    coeffs = full(model.S(ks, j))';
    parts = arrayfun(@(q) sprintf('%s:%s', ids{q}, roundText(coeffs(order(q)))), 1:numel(ids), ...
        'UniformOutput', false);
    stoichKeys{k} = strjoin(parts, ',');
end
[~, ~, gs] = unique(stoichKeys, 'stable');
for k = 1:max(gs)
    same = find(gs == k)';
    if numel(same) > 1
        texts = arrayfun(@(q) sprintf('%s [%g, %g]', survivors{q}, model.lb(rxnIdx(survivors{q})), ...
            model.ub(rxnIdx(survivors{q}))), same, 'UniformOutput', false);
        report('  NOTE: reactions with identical stoichiometry and different bounds, left unmerged: %s\n', ...
            strjoin(texts, ', '));
    end
end

% --- lipid pseudoreaction ------------------------------------------------------------------------
meanR = 0;
for i = 1:numel(inv.chains)
    n = sscanf(inv.chains(i).label, '%d:%d');   % the alkyl part R of C:D is C(C-1) H(2(C-1)+1-2D)
    meanR = meanR + fraction(i) * formulaMass(struct('C', n(1) - 1, 'H', 2 * (n(1) - 1) + 1 - 2 * n(2)));
end
jMerge = rxnIdx(layer.merge_rxn);
mergeIds = {};
mergeCoeffs = [];
for i = 1:numel(classAbundance)
    key = classAbundance(i).key;
    grams = classAbundance(i).value;
    plainRow = find(strcmp({plainBiomass.name}, key), 1);
    if ~isempty(plainRow)
        id = plainBiomass(plainRow).met;
        mw = formulaMass(formulaCounts(model.metFormulas{metIdx(id)}));
    else
        c = inv.classes(strcmp(classNames, key));
        id = c.biomassMet;
        counts = formulaCounts(c.formula);
        mw = formulaMass(counts) + counts.R * meanR;
    end
    mergeIds{end+1} = id; %#ok<AGROW>
    mergeCoeffs(end+1) = -grams / (mw / 1000); %#ok<AGROW>
end
mergeIds{end+1} = layer.lipid_met;
mergeCoeffs(end+1) = 1;
model = setColumns(model, {layer.merge_rxn}, {mergeIds}, {mergeCoeffs});
model.rxnNames{jMerge} = 'lipid pseudoreaction';
model.lb(jMerge) = 0;
model.ub(jMerge) = 1000;
if isfield(model, 'rev')
    model.rev(jMerge) = 0;
end

% --- remove orphaned metabolites -----------------------------------------------------------------
used = full(any(model.S ~= 0, 2));
isChainMet = ~cellfun(@isempty, regexp(model.metNames, '^C\d+:\d+ chain$', 'once'));
isSpeciesMet = ismember(model.mets, speciesIds(nonFa));
orphan = ~used & (isSpeciesMet | isChainMet | ismember(model.mets, {layer.backbone_met, layer.chain_met}) ...
    | ismember(model.mets, backboneMets));
model = removeMets(model, model.mets(orphan), false, false, false, false);
leftover = model.mets(endsWith(model.metNames, ' backbone') ...
    & ~ismember(cellfun(@(n) n(1:end-numel(' backbone')), model.metNames, 'UniformOutput', false), ...
    profile.excludedClasses));
if ~isempty(leftover)
    error('unslimer:backbonesLeft', 'backbone metabolites left in the pooled model: %s', ...
        strjoin(leftover', ', '));
end
report('  removed %d metabolites\n', nnz(orphan));
rxnIdx = indexMap(model.rxns);
metIdx = indexMap(model.mets);

% --- config --------------------------------------------------------------------------------------
config = struct();
config.tables = 'lipids/';
config.defaultCondition = condition;
config.pooledBiomassRxn = layer.merge_rxn;
config.slimeLayer = layer;
config.chains = inv.chains;
config.excludedClasses = profile.excludedClasses(:)';
config.pools = pools;
plainRows = struct('name', {}, 'positions', {}, 'nameStyle', {}, 'formula', {}, 'splitComp', {}, ...
    'backboneMet', {}, 'backboneFormula', {}, 'transportRxn', {}, 'biomassMet', {});
for i = 1:numel(plainBiomass)
    plainRows(end+1) = struct('name', plainBiomass(i).name, 'positions', 0, 'nameStyle', '', ...
        'formula', model.metFormulas{metIdx(plainBiomass(i).met)}, 'splitComp', '', ...
        'backboneMet', '', 'backboneFormula', '', 'transportRxn', '', ...
        'biomassMet', plainBiomass(i).met); %#ok<AGROW>
end
[~, order] = sort({inv.classes.name});
config.classes = [inv.classes(order), plainRows];
speciesKeys = cell(numel(species), 1);
for i = 1:numel(species)
    speciesKeys{i} = strjoin([{species(i).lipidClass, species(i).comp}, species(i).chains], char(1));
end
[~, order] = sort(speciesKeys);
config.species = species(order);

nonFaIds = speciesIds(nonFa);
speciesById = containers.Map(speciesIds, num2cell(1:numel(species)));
reactionRows = struct('parentRxn', {}, 'chains', {}, 'rxnId', {}, 'name', {}, 'gpr', {}, 'note', {}, ...
    'participants', {});
for n = 1:numel(original)
    if ~any(ismember(original(n).stoichIds, nonFaIds))
        continue;
    end
    parent = parentOf(original(n).id);
    jParent = rxnIdx(parent);
    parentNote = '';
    if hasNotes
        parentNote = model.rxnNotes{jParent};
    end
    gpr = original(n).gpr;
    if strcmp(gpr, model.grRules{jParent})
        gpr = '';
    end
    note = original(n).note;
    if strcmp(note, parentNote)
        note = '';
    end
    reactionRows(end+1) = struct('parentRxn', parent, ...
        'chains', reactionChains(original(n).stoichIds, species, speciesById), ...
        'rxnId', original(n).id, 'name', original(n).name, 'gpr', gpr, 'note', note, ...
        'participants', strjoin(sort(participantItems(original(n).stoichIds, species, speciesById, ...
        poolOf, coaLabel, faLabel, pools)), ',')); %#ok<AGROW>
end
[~, order] = sort(strcat({reactionRows.parentRxn}, char(1), {reactionRows.rxnId}));
config.reactions = reactionRows(order);
config.exceptions = struct('parentRxn', {}, 'action', {}, 'mapping', {});
config.unexpanded = unexpanded;
config.classAbundance = classAbundance;
config.chainAbundance = chainAbundance;

config.exceptions = findExceptions(model, config, original, parentOf, species, speciesById, ...
    poolOf, coaLabel, faLabel, pools, condition, report);
report('Output: %d reactions, %d metabolites\n', numel(model.rxns), numel(model.mets));
end

%% Helpers -------------------------------------------------------------------------------------
function printLog(verbose, varargin)
if verbose
    fprintf(varargin{:});
end
end

function [id, next] = takeId(next, prefix)
id = sprintf('%s_%04d', prefix, next.(prefix));
next.(prefix) = next.(prefix) + 1;
end

function next = nextNumericIds(model)
% The next free numeric s_ and r_ ids, counted from the ids of the model.
next = struct('s', 0, 'r', 0);
for ids = {model.mets, model.rxns}
    tokens = regexp(ids{1}, '^([sr])_(\d+)$', 'tokens', 'once');
    for i = 1:numel(tokens)
        if ~isempty(tokens{i})
            next.(tokens{i}{1}) = max(next.(tokens{i}{1}), str2double(tokens{i}{2}) + 1);
        end
    end
end
end

function map = indexMap(ids)
if isempty(ids)
    map = containers.Map('KeyType', 'char', 'ValueType', 'double');
else
    map = containers.Map(ids, num2cell(1:numel(ids)));
end
end

function comp = compOf(model, metId)
comp = model.comps{model.metComps(find(strcmp(model.mets, metId), 1))};
end

function kept = keepBackbone(kept, cls, comp, id, overwrite)
row = find(strcmp({kept.cls}, cls) & strcmp({kept.comp}, comp), 1);
if isempty(row)
    kept(end+1) = struct('cls', cls, 'comp', comp, 'id', id);
elseif overwrite
    kept(row).id = id;
end
end

function list = countValue(list, value)
% list is a matrix of [value, count] rows in order of first appearance.
row = [];
for k = 1:size(list, 1)
    if isequaln(list(k, 1), value)
        row = k;
        break;
    end
end
if isempty(row)
    list(end+1, :) = [value, 1];
else
    list(row, 2) = list(row, 2) + 1;
end
end

function value = mostCommon(list)
[~, k] = max(list(:, 2));      % the first row of the highest count
value = list(k, 1);
end

function [labels, ids] = setEntry(labels, ids, label, id, overwrite)
if nargin < 5
    overwrite = true;
end
k = find(strcmp(labels, label), 1);
if isempty(k)
    labels{end+1} = label;
    ids{end+1} = id;
elseif overwrite
    ids{k} = id;
end
end

function add = fillRxnFields(model, add, n)
% The fields addRxns needs for the other reaction attributes of the model.
add.subSystems = repmat({{''}}, n, 1);
if isfield(model, 'grRules')
    add.grRules = repmat({''}, n, 1);
end
if isfield(model, 'rxnNotes')
    add.rxnNotes = repmat({''}, n, 1);
end
if isfield(model, 'rxnConfidenceScores')
    add.rxnConfidenceScores = NaN(n, 1);
end
end

function model = setColumns(model, rxnIds, metsOf, coeffsOf)
% Replace the stoichiometry of the reactions: metsOf{i} are metabolite ids, coeffsOf{i} the
% coefficients, both as they are.
[~, rxnIdx] = ismember(rxnIds, model.rxns);
[i, j, v] = find(model.S);
drop = ismember(j, rxnIdx);
i = i(~drop);
j = j(~drop);
v = v(~drop);
metMap = indexMap(model.mets);
for n = 1:numel(rxnIds)
    ids = metsOf{n};
    rows = cellfun(@(id) metMap(id), ids(:));
    i = [i; rows]; %#ok<AGROW>
    j = [j; repmat(rxnIdx(n), numel(rows), 1)]; %#ok<AGROW>
    v = [v; coeffsOf{n}(:)]; %#ok<AGROW>
end
model.S = sparse(i, j, v, numel(model.mets), numel(model.rxns));
end

function text = roundText(x)
text = sprintf('%.10f', x);
if strcmp(text, '-0.0000000000')
    text = '0.0000000000';
end
end

function name = mergedName(names, mergeNames)
name = '';
if numel(names) == 1
    name = names{1};
    return;
end
for i = 1:numel(mergeNames)
    if isequal(sort(names), sort(unique(mergeNames(i).members)))
        name = mergeNames(i).name;
        return;
    end
end
end

function terms = topLevelOr(rule)
terms = {};
depth = 0;
start = 1;
i = 1;
while i <= numel(rule)
    if rule(i) == '('
        depth = depth + 1;
    elseif rule(i) == ')'
        depth = depth - 1;
    end
    if depth == 0 && i + 3 <= numel(rule) && strcmp(rule(i:i+3), ' or ')
        terms{end+1} = strtrim(rule(start:i-1)); %#ok<AGROW>
        start = i + 4;
        i = i + 4;
        continue;
    end
    i = i + 1;
end
terms{end+1} = strtrim(rule(start:end));
terms = terms(~cellfun(@isempty, terms));
end

function rule = gprUnion(rules)
terms = {};
for i = 1:numel(rules)
    for t = topLevelOr(rules{i})
        if ~ismember(t{1}, terms)
            terms{end+1} = t{1}; %#ok<AGROW>
        end
    end
end
rule = strjoin(terms, ' or ');
end

function text = reactionChains(stoichIds, species, speciesById)
% The chain configurations of the widest participants of a reaction, as in reactions.tsv.
configs = {};
for i = 1:numel(stoichIds)
    if isKey(speciesById, stoichIds{i})
        configs{end+1} = species(speciesById(stoichIds{i})).chains; %#ok<AGROW>
    end
end
width = max(cellfun(@(c) nnz(~cellfun(@isempty, c)), configs));
texts = {};
for i = 1:numel(configs)
    if nnz(~cellfun(@isempty, configs{i})) == width
        t = strjoin(configs{i}, ';');
        if ~ismember(t, texts)
            texts{end+1} = t; %#ok<AGROW>
        end
    end
end
text = strjoin(texts, '|');
end

function rows = findExceptions(model, config, original, parentOf, species, speciesById, poolOf, ...
        coaLabel, faLabel, pools, condition, report)
% Expand the pooled model with slimer's balance and list what differs from the input model.
%
% For every pooled reaction whose expansion differs from the input, one 'map' row per
% chain-specific reaction of the input gives the configuration of each participant.
faClass = 'fatty acid';
first = slimer(model, config, condition, 'ambiguity', 'first', 'plan', true, 'verbose', false);
strict = slimer(model, config, condition, 'ambiguity', 'strict', 'plan', true, 'verbose', false);
failed = union(first.failed, strict.failed);
mine = tally(first.parents, first.keys);
published = tally({config.reactions.parentRxn}, ...
    arrayfun(@(r) normalisedChains(r.chains), config.reactions, 'UniformOutput', false));
allParents = union(mine.keys, published.keys);
differing = {};
for i = 1:numel(allParents)
    p = allParents{i};
    if ~isequal(countsOf(mine, p), countsOf(published, p)) || ismember(p, failed)
        differing{end+1} = p; %#ok<AGROW>
    end
end

nonFaIds = {};
for i = 1:numel(species)
    if ~strcmp(species(i).lipidClass, faClass)
        nonFaIds{end+1} = species(i).metId; %#ok<AGROW>
    end
end
rows = struct('parentRxn', {}, 'action', {}, 'mapping', {});
[~, order] = sort({original.id});
for n = order
    parent = parentOf(original(n).id);
    stoichIds = original(n).stoichIds;
    if ~ismember(parent, differing) || ~any(ismember(stoichIds, nonFaIds))
        continue;
    end
    items = participantItems(stoichIds, species, speciesById, poolOf, coaLabel, faLabel, pools);
    rows(end+1) = struct('parentRxn', parent, 'action', 'map', 'mapping', strjoin(items, ',')); %#ok<AGROW>
end
report('  %d pooled reactions expand differently from the input and get %d rows in exceptions.tsv\n', ...
    numel(differing), numel(rows));
end

function items = participantItems(stoichIds, species, speciesById, poolOf, coaLabel, faLabel, pools)
% The met=chains items of the class and pool participants of a chain-specific reaction.
faClass = 'fatty acid';
items = {};
for k = 1:numel(stoichIds)
    id = stoichIds{k};
    if isKey(speciesById, id)
        s = species(speciesById(id));
        if ~strcmp(s.lipidClass, faClass)
            items{end+1} = sprintf('%s=%s', s.parentMet, strjoin(s.chains, ';')); %#ok<AGROW>
        else
            poolIdx = find(strcmp({pools.kind}, 'fatty_acid') & strcmp({pools.comp}, s.comp), 1);
            items{end+1} = sprintf('%s=%s', pools(poolIdx).met, s.chains{1}); %#ok<AGROW>
        end
    elseif isKey(poolOf, id)
        if isKey(coaLabel, id)
            label = coaLabel(id);
        else
            label = faLabel(id);
        end
        items{end+1} = sprintf('%s=%s', poolOf(id), label); %#ok<AGROW>
    end
end
end

function text = normalisedChains(text)
text = strjoin(sort(unique(strsplit(text, '|', 'CollapseDelimiters', false))), '|');
end

function t = tally(parents, keys)
% number of expansions per parent and key
t = containers.Map('KeyType', 'char', 'ValueType', 'any');
for i = 1:numel(parents)
    if isKey(t, parents{i})
        m = t(parents{i});
    else
        m = containers.Map('KeyType', 'char', 'ValueType', 'double');
    end
    if isKey(m, keys{i})
        m(keys{i}) = m(keys{i}) + 1;
    else
        m(keys{i}) = 1;
    end
    t(parents{i}) = m;
end
end

function c = countsOf(t, parent)
% sorted keys and counts of one parent, for comparison
if ~isKey(t, parent)
    c = {{}, []};
    return;
end
m = t(parent);
k = sort(m.keys);
c = {k, cellfun(@(x) m(x), k)};
end

%% Reading the SLIME model -----------------------------------------------------------------------
function inv = readInventory(model, profile)
layer = profile.slimeLayer;
faClass = 'fatty acid';
metIdx = indexMap(model.mets);
rxnIdx = indexMap(model.rxns);

% chains
jChain = rxnIdx(layer.chain_rxn);
col = model.S(:, jChain);
cand = find(col < 0)';
[~, order] = sort(model.mets(cand));
cand = cand(order);
chains = struct('label', {}, 'formula', {}, 'chainMet', {}, 'acylCoa', {}, 'fattyAcid', {}, 'code', {});
chainMolar = [];
names = {profile.chainNames.label};
for k = cand
    tokens = regexp(model.metNames{k}, '^C(\d+:\d+) chain$', 'tokens', 'once');
    if isempty(tokens)
        continue;
    end
    label = tokens{1};
    row = find(strcmp(names, label), 1);
    if isempty(row)
        error('unslimer:unknownChain', 'the profile has no chain_names entry for %s', label);
    end
    cn = profile.chainNames(row);
    acyl = sort(model.mets(ismember(model.metNames, cn.acylCoa)))';
    fatty = sort(model.mets(strcmp(model.metNames, cn.fattyAcid)))';
    chains(end+1) = struct('label', label, 'formula', model.metFormulas{k}, 'chainMet', model.mets{k}, ...
        'acylCoa', {acyl}, 'fattyAcid', {fatty}, 'code', ''); %#ok<AGROW>
    chainMolar(end+1) = -full(col(k)) / (formulaMass(formulaCounts(model.metFormulas{k})) / 1000); %#ok<AGROW>
end

% names of the lookup classes
lookupNames = containers.Map('KeyType', 'char', 'ValueType', 'any');
for i = 1:numel(profile.lookupClasses)
    for c = 1:numel(chains)
        fa = profile.chainNames(strcmp(names, chains(c).label)).fattyAcid;
        lookupNames(strrep(profile.lookupClasses(i).template, '{fatty_acid}', fa)) = ...
            {profile.lookupClasses(i).class, chains(c).label};
    end
end
faLabel = containers.Map('KeyType', 'char', 'ValueType', 'char');
for c = 1:numel(chains)
    for m = chains(c).fattyAcid
        faLabel(m{1}) = chains(c).label;
    end
end

% split reactions: species metabolite -> reaction index
splitOf = containers.Map('KeyType', 'char', 'ValueType', 'double');
for j = find(contains(model.rxnNames, 'SLIME rxn'))'
    ks = find(model.S(:, j) < 0)';
    ks = ks(~strcmp(model.metNames(ks), 'H+'));
    if numel(ks) ~= 1
        error('unslimer:badSplit', 'split reaction %s does not have exactly one substrate', model.rxns{j});
    end
    splitOf(model.mets{ks}) = j;
end

species = struct('lipidClass', {}, 'comp', {}, 'chains', {}, 'parentMet', {}, 'metId', {}, ...
    'name', {}, 'formula', {}, 'splitRxnId', {});
styleOf = {};       % style of each species, in the order of the species
for k = 1:numel(model.mets)
    parsed = parseSpeciesName(model.metNames{k});
    if ~isempty(parsed)
        cls = parsed.cls;
        style = parsed.style;
        chainsOf = parsed.chains;
    elseif isKey(lookupNames, model.metNames{k})
        v = lookupNames(model.metNames{k});
        cls = v{1};
        style = 'lookup';
        chainsOf = {v{2}};
    elseif isKey(faLabel, model.mets{k}) && isKey(splitOf, model.mets{k})
        cls = faClass;
        style = 'metabolite';
        chainsOf = {faLabel(model.mets{k})};
    else
        continue;
    end
    if ismember(cls, profile.excludedClasses)
        continue;
    end
    species(end+1) = struct('lipidClass', cls, 'comp', model.comps{model.metComps(k)}, ...
        'chains', {chainsOf}, 'parentMet', '', 'metId', model.mets{k}, 'name', model.metNames{k}, ...
        'formula', '', 'splitRxnId', ''); %#ok<AGROW>
    styleOf{end+1} = style; %#ok<AGROW>
end

backboneCol = model.S(:, rxnIdx(layer.backbone_rxn));
inBiomass = model.mets(backboneCol < 0);
classNames = sort(unique({species.lipidClass}));
classes = struct('name', {}, 'positions', {}, 'nameStyle', {}, 'formula', {}, 'splitComp', {}, ...
    'backboneMet', {}, 'backboneFormula', {}, 'transportRxn', {}, 'biomassMet', {});
for ci = 1:numel(classNames)
    cls = classNames{ci};
    memberIdx = find(strcmp({species.lipidClass}, cls));
    style = firstMost(styleOf(memberIdx));
    generic = cell(1, numel(memberIdx));
    for q = 1:numel(memberIdx)
        s = species(memberIdx(q));
        generic{q} = formulaChains(model.metFormulas{metIdx(s.metId)}, s.chains(~cellfun(@isempty, s.chains)), 'generic');
    end
    classFormula = firstMost(generic);
    for q = 1:numel(memberIdx)
        if ~strcmp(generic{q}, classFormula)
            species(memberIdx(q)).formula = model.metFormulas{metIdx(species(memberIdx(q)).metId)};
        end
    end
    c = struct('name', cls, 'positions', max(cellfun(@numel, {species(memberIdx).chains})), ...
        'nameStyle', style, 'formula', classFormula, 'splitComp', '', 'backboneMet', '', ...
        'backboneFormula', '', 'transportRxn', '', 'biomassMet', '');
    splits = [];
    for q = memberIdx
        if isKey(splitOf, species(q).metId)
            splits(end+1) = splitOf(species(q).metId); %#ok<AGROW>
        end
    end
    if ~isempty(splits)
        backbone = {};
        for j = splits
            for k = find(model.S(:, j) > 0)'
                if endsWith(model.metNames{k}, ' backbone')
                    backbone{end+1} = model.mets{k}; %#ok<AGROW>
                end
            end
        end
        backbone = unique(backbone);
        if numel(backbone) ~= 1
            error('unslimer:backbone', 'the split reactions of %s have %d backbone metabolites', ...
                cls, numel(backbone));
        end
        b = metIdx(backbone{1});
        biomassMet = biomassEnd(model, b, inBiomass);
        if ~isempty(biomassMet)
            c.splitComp = model.comps{model.metComps(b)};
            c.backboneMet = model.mets{b};
            c.backboneFormula = model.metFormulas{b};
            c.biomassMet = model.mets{biomassMet};
            if biomassMet ~= b
                j = find(full(sum(model.S ~= 0, 1)) == 2 & model.S(b, :) ~= 0 & model.S(biomassMet, :) ~= 0, 1);
                if isempty(j)
                    error('unslimer:noTransport', 'no transport reaction from %s to %s', ...
                        model.mets{b}, model.mets{biomassMet});
                end
                c.transportRxn = model.rxns{j};
            end
            for q = memberIdx
                if isKey(splitOf, species(q).metId)
                    species(q).splitRxnId = model.rxns{splitOf(species(q).metId)};
                end
            end
        end
    end
    classes(end+1) = c; %#ok<AGROW>
end

for i = 1:numel(species)
    c = classes(strcmp({classes.name}, species(i).lipidClass));
    if ismember(c.nameStyle, {'positional', 'single'}) && strcmp(speciesName(c, species(i).chains), species(i).name)
        species(i).name = '';
    end
end
inv = struct('chains', chains, 'chainMolar', chainMolar, 'classes', classes, 'species', species);
end

function value = firstMost(items)
% the most frequent item; the first one seen wins a tie
[u, ~, g] = unique(items, 'stable');
[~, k] = max(accumarray(g(:), 1));
value = u{k};
end

function k = biomassEnd(model, b, inBiomass)
% index of the metabolite in the lipid backbone pseudoreaction that backbone b reaches
k = [];
if ismember(model.mets{b}, inBiomass)
    k = b;
    return;
end
for j = find(model.S(b, :) ~= 0)
    for m = find(model.S(:, j) ~= 0)'
        if m ~= b && strcmp(model.metNames{m}, model.metNames{b}) && ismember(model.mets{m}, inBiomass)
            k = m;
            return;
        end
    end
end
end

function model = addNamedMets(model, add)
% addMets refuses a name that exists in the compartment, a pooled model may have it. The
% metabolites are added with their ids as names and renamed.
if isempty(add.mets)
    return;
end
names = add.metNames;
add.metNames = add.mets;
model = addMets(model, add, false);
[~, idx] = ismember(add.mets, model.mets);
model.metNames(idx) = names;
end

function parsed = parseSpeciesName(name)
% parseSpeciesName  Split a species name with a chain annotation into class, style and chains.
%
% 'phosphatidylcholine (1-16:0, 2-18:1, 4-16:1)' gives the class 'phosphatidylcholine', the
% style 'positional' and the chains {'16:0','18:1','','16:1'}; '1-monoglyceride (16:0)' gives
% the style 'single' and the chains {'16:0'}.
%
% Parameters
% ----------
% name : char
%     metabolite name.
%
% Returns
% -------
% parsed : struct
%     struct with the fields cls, style and chains, or [] when the name has no chain
%     annotation.

parsed = [];
tokens = regexp(name, '^(.*?)\s*\(([^()]*\d+:\d+[^()]*)\)$', 'tokens', 'once');
if isempty(tokens)
    return;
end
parts = strtrim(strsplit(tokens{2}, ','));
if numel(parts) == 1 && ~isempty(regexp(parts{1}, '^\d+:\d+$', 'once'))
    parsed = struct('cls', tokens{1}, 'style', 'single', 'chains', {parts});
    return;
end
positions = zeros(1, numel(parts));
labels = cell(1, numel(parts));
for i = 1:numel(parts)
    p = regexp(parts{i}, '^(\d+)-(\d+:\d+)$', 'tokens', 'once');
    if isempty(p)
        return;
    end
    positions(i) = str2double(p{1});
    labels{i} = p{2};
end
chains = repmat({''}, 1, max(positions));
chains(positions) = labels;
parsed = struct('cls', tokens{1}, 'style', 'positional', 'chains', {chains});
end
