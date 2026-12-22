function model = slimer(model, config, varargin)
% slimer  Convert a pooled lipid model into the SLIME model.
%
% In the pooled model each lipid class is one metabolite per compartment, and the acyl-CoA
% and fatty acid pools stand for all chains. slimer gives every chain configuration of a class
% its own metabolite (a species), expands each reaction that uses a class or a pool into the
% chain-specific reactions, and merges backbone and chains into the lipid biomass through the
% SLIME pseudoreactions. The chain-specific reactions are found by balancing the acyl chains
% of each reaction; the reactions that the balance leaves ambiguous are decided in the
% exceptions table of the config. The Python counterpart is raven_toolbox.lipids.slimer.
%
% A class without chains, such as ergosterol, enters the lipid backbone pseudoreaction in
% mmol/gDW, and the backbones enter in g/gDW. getBiomassFractions converts such a class to g/gDW
% if its molar mass is given in the field metabolite_mass of the biomass config.
%
% Parameters
% ----------
% model : struct
%     pooled RAVEN model. Its numeric ids for the class and pool metabolites must be those of
%     the config.
% config : struct
%     lipid config from readLipidConfig.
% condition : char, optional
%     condition column of the abundance tables (default: config.defaultCondition).
%
% Name-Value Arguments
% --------------------
% ambiguity : char
%     'strict' (default) stops with an error for a reaction whose expansion the balance and
%     the config leave ambiguous; 'first' takes the first expansion.
% verbose : logical
%     true to print a summary (default true).
% plan : logical
%     true to return, instead of the model, a struct with the expansions that the balance gives
%     for each reaction and the reactions that it cannot expand; the model is not changed. unslimer
%     uses it to find the reactions that need rows in exceptions.tsv (default false).
%
% Returns
% -------
% model : struct
%     the SLIME model.
%
% Examples
% --------
%     config = readLipidConfig('data/yeastgem/config.yml');
%     slimeModel = slimer(pooledModel, config, 'REF');
%
% See also
% --------
% readLipidConfig, setLipidComposition

condition = '';
if ~isempty(varargin) && (ischar(varargin{1}) || isstring(varargin{1})) ...
        && ~ismember(char(varargin{1}), {'ambiguity', 'verbose', 'plan'})
    condition = char(varargin{1});
    varargin(1) = [];
end
p = parseRAVENargs(varargin, {'ambiguity', 'strict'; 'verbose', true; 'plan', false});
if ~ismember(p.ambiguity, {'strict', 'first'})
    error('slimer:badAmbiguity', 'ambiguity must be ''strict'' or ''first''');
end
if isempty(condition)
    condition = config.defaultCondition;
end
if ~isfield(model, 'genes') || ~isfield(model, 'grRules')
    % a model without genes, as a pooled test model can be, still needs the gene fields for addRxns
    model.genes = cell(0, 1);
    model.grRules = repmat({''}, numel(model.rxns), 1);
    model.rxnGeneMat = sparse(numel(model.rxns), 0);
end
st = initialState(model, config, condition, p.ambiguity);
if p.plan
    st = readPools(st, model);
    [~, expansions, ~, failed] = expandAll(st, model);
    model = struct('parents', {{expansions.parent}}, 'keys', {{expansions.key}}, 'failed', {failed});
    return;
end
report = @(varargin) printLog(p.verbose, varargin{:});
timer = tic;
report('Input: %d reactions, %d metabolites\n', numel(model.rxns), numel(model.mets));

checkIds(st, model);
[supply, demand] = chainBalance(config, condition);
if demand > 0
    difference = supply / demand - 1;
    report('  chains supplied by the chain abundances: %+.2f %% of those the classes need\n', 100 * difference);
    if abs(difference) > 0.005
        warning('slimer:chainBalance', ['the chain abundances of ''%s'' supply %.4g mmol/gDW of chains ' ...
            'and the class abundances need %.4g (%+.2f %%); the SLIME model can only grow when the two ' ...
            'agree within a few tenths of a percent (balanceChainAbundance scales the chain abundances ' ...
            'to the classes)'], condition, supply, demand, 100 * difference);
    end
end
st = readPools(st, model);
[parents, expansions, errors] = expandAll(st, model);
if ~isempty(errors)
    error('slimer:cannotExpand', '%d reactions cannot be expanded:\n  %s', ...
        numel(errors), strjoin(errors, '\n  '));
end
report('  expanded %d reactions into %d (%.0f s)\n', numel(parents), numel(expansions), toc(timer));

% Attributes of the parents are read before they are removed.
parentIdx = cellfun(@(id) find(strcmp(model.rxns, id), 1), parents);
parentAttr = struct('rxnNames', {model.rxnNames(parentIdx)}, ...
    'lb', model.lb(parentIdx), 'ub', model.ub(parentIdx));
for f = {'subSystems', 'grRules', 'rxnNotes', 'eccodes', 'rxnReferences', 'rxnConfidenceScores', 'rxnMiriams'}
    if isfield(model, f{1}) && numel(model.(f{1})) == numel(model.rxns)
        parentAttr.(f{1}) = model.(f{1})(parentIdx);
    end
end

[model, speciesIds] = makeSpecies(st, model);
[model, backboneTargets] = makeBackbones(st, model);

poolRxnIds = cellfun(@(x) x, {st.pool.rxn}, 'UniformOutput', false);
model = removeReactions(model, [parents(:); poolRxnIds(:)], false, false, false);

report('  species, backbones and removals done (%.0f s)\n', toc(timer));
model = addExpansions(st, model, parents, parentAttr, expansions);
report('  expanded reactions added (%.0f s)\n', toc(timer));
[model, splitCount] = addLayer(st, model, speciesIds);
model = setMerge(st, model);
model = setSboTerms(st, model, speciesIds, backboneTargets);

% Pool metabolites and class metabolites that no reaction uses any more.
keep = [{st.config.classes.backboneMet}, {st.config.classes.biomassMet}, ...
    {st.config.unexpanded.met}];
candidates = [{st.pool.met}, st.classMetIds];
used = full(any(model.S ~= 0, 2));
isOrphan = ismember(model.mets, candidates) & ~used & ~ismember(model.mets, keep);
model = removeMets(model, model.mets(isOrphan), false, false, false, false);
report('  removed %d pooling reactions and %d metabolites; added %d species and %d split reactions\n', ...
    numel(poolRxnIds), nnz(isOrphan), numel(speciesIds), splitCount);
report('Output: %d reactions, %d metabolites\n', numel(model.rxns), numel(model.mets));
end

function printLog(verbose, varargin)
if verbose
    fprintf(varargin{:});
end
end

%% State ---------------------------------------------------------------------------------------
function st = initialState(model, config, condition, ambiguity)
st.config = config;
st.condition = condition;
st.ambiguity = ambiguity;
st.faClass = 'fatty acid';
st.classNames = {config.classes.name};
st.chainLabels = {config.chains.label};
% the labels that vectors of chain counts are indexed by
labels = st.chainLabels;
for i = 1:numel(config.species)
    labels = [labels, config.species(i).chains(~cellfun(@isempty, config.species(i).chains))]; %#ok<AGROW>
end
st.universe = unique(labels, 'stable');
% species of chain-specific classes: by (class, comp, chains) and by (class, comp)
st.speciesKey = containers.Map('KeyType', 'char', 'ValueType', 'double');
st.domain = containers.Map('KeyType', 'char', 'ValueType', 'any');
for i = 1:numel(config.species)
    s = config.species(i);
    if strcmp(s.lipidClass, st.faClass)
        continue;
    end
    st.speciesKey([s.lipidClass '|' s.comp '|' strjoin(s.chains, ';')]) = i;
    k = [s.lipidClass '|' s.comp];
    if isKey(st.domain, k)
        st.domain(k) = [st.domain(k), i];
    else
        st.domain(k) = i;
    end
end
st.classMet = containers.Map('KeyType', 'char', 'ValueType', 'any');   % parent met -> {class idx, comp}
st.classMetIds = {};
domainKeys = keys(st.domain);
for i = 1:numel(domainKeys)
    members = st.domain(domainKeys{i});
    s = config.species(members(1));
    st.classMet(s.parentMet) = {find(strcmp(st.classNames, s.lipidClass), 1), s.comp};
    st.classMetIds{end+1} = s.parentMet;
end
st.layerRxns = [{config.classes.transportRxn}, {config.pooledBiomassRxn}];
st.layerRxns = st.layerRxns(~cellfun(@isempty, st.layerRxns));
% rows of reactions.tsv by parent and configuration
st.rowKey = cell(numel(config.reactions), 1);
st.rowParticipants = cell(numel(config.reactions), 1);
for i = 1:numel(config.reactions)
    r = config.reactions(i);
    st.rowKey{i} = [r.parentRxn '#' normaliseKey(strsplit(r.chains, '|', 'CollapseDelimiters', false))];
    % a row with participants belongs to the expansion that has them, whatever its place in the table
    st.rowParticipants{i} = '';
    if isfield(r, 'participants') && ~isempty(r.participants)
        st.rowParticipants{i} = [r.parentRxn '#' normaliseKey(strsplit(r.participants, ',', 'CollapseDelimiters', false))];
    end
end
st.exceptions = config.exceptions;
end

function key = normaliseKey(texts)
key = strjoin(sort(unique(texts)), '|');
end

function tf = isSplit(st, s)
cls = st.config.classes(strcmp(st.classNames, s.lipidClass));
tf = ~isempty(cls.splitComp) && strcmp(s.comp, cls.splitComp) && ~isempty(cls.biomassMet);
end

function id = speciesId(st, s)
if ~isempty(s.metId)
    id = s.metId;
else
    id = sprintf('slm_%s_%s', regexprep(s.parentMet, '^[^_]*_', ''), chainCode(s.chains, st.config));
end
end

function id = splitId(st, s)
if ~isempty(s.splitRxnId)
    id = s.splitRxnId;
else
    id = sprintf('sls_%s_%s', regexprep(s.parentMet, '^[^_]*_', ''), chainCode(s.chains, st.config));
end
end

%% Step 1: refuse when created ids exist --------------------------------------------------------
function checkIds(st, model)
cfg = st.config;
mets = {};
rxns = {};
for i = 1:numel(cfg.species)
    s = cfg.species(i);
    if ~strcmp(s.lipidClass, st.faClass)
        mets{end+1} = speciesId(st, s); %#ok<AGROW>
    end
    if isSplit(st, s)
        rxns{end+1} = splitId(st, s); %#ok<AGROW>
    end
end
mets = [mets, {cfg.chains.chainMet}, {cfg.slimeLayer.backbone_met, cfg.slimeLayer.chain_met}];
for i = 1:numel(cfg.reactions)
    if ~strcmp(cfg.reactions(i).rxnId, cfg.reactions(i).parentRxn)
        rxns{end+1} = cfg.reactions(i).rxnId; %#ok<AGROW>
    end
end
rxns = [rxns, {cfg.slimeLayer.backbone_rxn, cfg.slimeLayer.chain_rxn, ...
    cfg.slimeLayer.backbone_exchange, cfg.slimeLayer.chain_exchange}];
mets = mets(~cellfun(@isempty, mets));
present = [mets(ismember(mets, model.mets)), rxns(ismember(rxns, model.rxns))];
if ~isempty(present)
    present = unique(present);
    error('slimer:existingIds', 'the model already contains ids that the config creates: %s', ...
        strjoin(present(1:min(10, numel(present))), ', '));
end
end

%% Step 2: pools -----------------------------------------------------------------------------------
function st = readPools(st, model)
cfg = st.config;
labelOf = struct('acyl_coa', containers.Map(), 'fatty_acid', containers.Map());
for i = 1:numel(cfg.chains)
    for m = cfg.chains(i).acylCoa
        labelOf.acyl_coa(m{1}) = cfg.chains(i).label;
    end
    for m = cfg.chains(i).fattyAcid
        labelOf.fatty_acid(m{1}) = cfg.chains(i).label;
    end
end
st.pool = struct('kind', {}, 'comp', {}, 'met', {}, 'rxn', {}, 'labels', {}, 'ids', {});
for p = 1:numel(cfg.pools)
    pool = cfg.pools(p);
    if ~ismember(pool.rxn, model.rxns)
        error('slimer:missingId', 'the model has no reaction ''%s''', pool.rxn);
    end
    [members, chainIdx] = poolMembers(model, cfg.chains, pool);
    ids = reshape(model.mets(members), 1, []);
    [labels, order] = sort(reshape({cfg.chains(chainIdx).label}, 1, []));
    st.pool(end+1) = struct('kind', pool.kind, 'comp', pool.comp, 'met', pool.met, ...
        'rxn', pool.rxn, 'labels', {labels}, 'ids', {ids(order)});
end
st.poolIndex = containers.Map('KeyType', 'char', 'ValueType', 'double');
for i = 1:numel(st.pool)
    st.poolIndex(st.pool(i).met) = i;
end
st.fixed = containers.Map('KeyType', 'char', 'ValueType', 'char');
for kind = {'acyl_coa', 'fatty_acid'}
    map = labelOf.(kind{1});
    for k = keys(map)
        st.fixed(k{1}) = map(k{1});
    end
end
end

%% Step 3: expansion --------------------------------------------------------------------------------
function [parents, expansions, errors, failed] = expandAll(st, model)
parents = {};
failed = {};
expansions = struct('stoichIds', {}, 'stoichCoeffs', {}, 'key', {}, 'participants', {}, 'parent', {}, ...
    'rowIdx', {}, 'id', {});
errors = {};
skipIds = [st.layerRxns, {st.pool.rxn}];
for j = 1:numel(model.rxns)
    rxnId = model.rxns{j};
    if ismember(rxnId, skipIds)
        continue;
    end
    parts = partsOf(st, model, j);
    if isempty(parts)
        continue;
    end
    rows = st.exceptions(strcmp({st.exceptions.parentRxn}, rxnId));
    if any(strcmp({rows.action}, 'skip'))
        continue;
    end
    solutions = balanced(st, parts);
    if isempty(solutions)
        errors{end+1} = sprintf('%s (%s): the chains do not balance; add it to exceptions.tsv', ...
            rxnId, model.rxnNames{j}); %#ok<AGROW>
        failed{end+1} = rxnId; %#ok<AGROW>
        continue;
    end
    try
        maps = rows(strcmp({rows.action}, 'map'));
        if ~isempty(maps)
            chosen = mappedSolutions(rxnId, parts, solutions, maps);
        else
            chosen = selectSolutions(st, rxnId, model.rxnNames{j}, parts, solutions);
        end
    catch err
        if startsWith(err.identifier, 'slimer:')
            errors{end+1} = err.message; %#ok<AGROW>
            failed{end+1} = rxnId; %#ok<AGROW>
            continue;
        end
        rethrow(err);
    end
    parents{end+1} = rxnId; %#ok<AGROW>
    used = containers.Map('KeyType', 'char', 'ValueType', 'double');
    for a = 1:size(chosen, 1)
        e = expandOne(st, model, j, parts, chosen(a, :));
        exact = find(strcmp(st.rowParticipants, [rxnId '#' e.participants]), 1);
        % the rows without participants go to the other expansions of the key in the order of the table
        rowsOfKey = find(strcmp(st.rowKey, [rxnId '#' e.key]) & cellfun(@isempty, st.rowParticipants));
        n = 0;
        if isKey(used, e.key)
            n = used(e.key);
        end
        used(e.key) = n + 1;
        if ~isempty(exact)
            used(e.key) = n;
            e.rowIdx = exact;
            e.id = st.config.reactions(e.rowIdx).rxnId;
        elseif n < numel(rowsOfKey)
            e.rowIdx = rowsOfKey(n + 1);
            e.id = st.config.reactions(e.rowIdx).rxnId;
        else
            e.rowIdx = 0;
            codes = cellfun(@(t) chainCode(chainsFromText(t), st.config), strsplit(e.key, '|', ...
                'CollapseDelimiters', false), 'UniformOutput', false);
            e.id = sprintf('slr_%s_%s', regexprep(rxnId, '^[^_]*_', ''), strjoin(codes, '_'));
        end
        e.parent = rxnId;
        expansions(end+1) = e; %#ok<AGROW>
    end
    % expansions without a row that share a chain key differ only in their participants: they are
    % told apart by the rank of their participants, which does not depend on order
    mine = find(strcmp({expansions.parent}, rxnId) & [expansions.rowIdx] == 0);
    keys = reshape({expansions(mine).key}, 1, []);
    for key = reshape(unique(keys), 1, [])
        group = mine(strcmp(keys, key{1}));
        if numel(group) > 1
            [~, order] = sort({expansions(group).participants});
            for rank = 1:numel(group)
                expansions(group(order(rank))).id = sprintf('%s_%d', expansions(group(order(rank))).id, rank);
            end
        end
    end
end
end

function parts = partsOf(st, model, j)
parts = [];
touchesClass = false;
for k = find(model.S(:, j))'
    metId = model.mets{k};
    coeff = full(model.S(k, j));
    n = 0;
    part = struct('met', metId, 'coeff', n, 'kind', '', 'clsIdx', 0, 'comp', '', ...
        'optChains', {{}}, 'optVec', [], 'labels', {{}}, 'ids', {{}});
    if isKey(st.classMet, metId) || isKey(st.poolIndex, metId) || isKey(st.fixed, metId)
        n = asInteger(coeff, model.rxns{j});
        part.coeff = n;
    end
    if isKey(st.classMet, metId)
        info = st.classMet(metId);
        part.kind = 'lipid';
        part.clsIdx = info{1};
        part.comp = info{2};
        members = st.domain([st.classNames{info{1}} '|' info{2}]);
        for i = members
            part.optChains{end+1} = st.config.species(i).chains;
        end
        touchesClass = true;
    elseif isKey(st.poolIndex, metId)
        pool = st.pool(st.poolIndex(metId));
        part.kind = pool.kind;
        part.comp = pool.comp;
        part.labels = pool.labels;
        part.ids = pool.ids;
        for i = 1:numel(pool.labels)
            part.optChains{end+1} = pool.labels(i);
        end
    elseif isKey(st.fixed, metId)
        part.kind = 'fixed';
        part.comp = model.comps{model.metComps(k)};
        part.optChains = {{st.fixed(metId)}};
    else
        continue;
    end
    vec = zeros(numel(part.optChains), numel(st.universe));
    for i = 1:numel(part.optChains)
        for c = part.optChains{i}
            if ~isempty(c{1})
                vec(i, strcmp(st.universe, c{1})) = vec(i, strcmp(st.universe, c{1})) + n;
            end
        end
    end
    part.optVec = vec;
    if isempty(parts)
        parts = part;
    else
        parts(end+1) = part; %#ok<AGROW>
    end
end
if ~touchesClass
    parts = [];
end
end

function n = asInteger(value, rxnId)
if abs(value - round(value)) > 1e-9
    error('slimer:nonInteger', 'reaction %s has the non-integer coefficient %g on a lipid', ...
        rxnId, value);
end
n = round(value);
end

function solutions = balanced(st, parts) %#ok<INUSL>
% All assignments (option index per part, one row per assignment) whose chains balance, in the
% order of the Python implementation: the parts with fewest options vary slowest. The
% combinations of all but the last part are built one option of the slowest part at a time, so
% that the memory use is that of the remaining parts.
nU = size(parts(1).optVec, 2);
fixedVec = zeros(1, nU);
free = [];
for i = 1:numel(parts)
    if size(parts(i).optVec, 1) == 1 && strcmp(parts(i).kind, 'fixed')
        fixedVec = fixedVec + parts(i).optVec(1, :);
    else
        free(end+1) = i; %#ok<AGROW>
    end
end
solutions = zeros(0, numel(parts));
if isempty(free)
    return;
end
[~, order] = sort(arrayfun(@(i) size(parts(i).optVec, 1), free));   % stable
free = free(order);
rest = free(1:end-1);
last = free(end);
[uniqueLast, ~, group] = unique(parts(last).optVec, 'rows');

blocks = {};
if isempty(rest)
    blocks{1} = matchBlock(parts, rest, last, zeros(1, 0), fixedVec, uniqueLast, group);
else
    first = rest(1);
    tail = rest(2:end);
    size1 = 1;
    for i = tail
        size1 = size1 * size(parts(i).optVec, 1);
    end
    if size1 * nU > 5e7
        error('slimer:tooManyCombinations', ...
            'too many chain combinations to balance in one reaction (%g)', size1);
    end
    for o = 1:size(parts(first).optVec, 1)
        [combos, totals] = productOf(parts, tail, fixedVec + parts(first).optVec(o, :));
        combos = [repmat(o, size(combos, 1), 1), combos];
        blocks{end+1} = matchBlock(parts, rest, last, combos, totals, uniqueLast, group); %#ok<AGROW>
    end
end
if ~isempty(blocks)
    solutions = vertcat(blocks{:});
end
end

function [combos, totals] = productOf(parts, indices, startTotal)
% Option indices and chain totals of all combinations of the parts, the first part slowest.
combos = zeros(1, 0);
totals = startTotal;
for i = indices
    nOpt = size(parts(i).optVec, 1);
    nCombos = size(combos, 1);
    combos = [repelem(combos, nOpt, 1), repmat((1:nOpt)', nCombos, 1)];
    totals = repelem(totals, nOpt, 1) + repmat(parts(i).optVec, nCombos, 1);
end
end

function rows = matchBlock(parts, rest, last, combos, totals, uniqueLast, group)
% The assignments of a block of combinations whose chains the last part balances.
[found, where] = ismember(-totals, uniqueLast, 'rows');
rowsOut = {};
for c = find(found)'
    for j = find(group == where(c))'
        assignment = ones(1, numel(parts));
        assignment(rest) = combos(c, :);
        assignment(last) = j;
        rowsOut{end+1} = assignment; %#ok<AGROW>
    end
end
if isempty(rowsOut)
    rows = zeros(0, numel(parts));
else
    rows = vertcat(rowsOut{:});
end
end

function v = violationCount(parts, assignment)
v = 0;
for i = 1:numel(parts)
    p = parts(i);
    if ~strcmp(p.kind, 'lipid') || p.coeff >= 0 || p.metaboliteStyle
        continue;
    end
    x = p.optChains{assignment(i)};
    for k = 1:numel(parts)
        q = parts(k);
        if ~strcmp(q.kind, 'lipid') || q.coeff <= 0 || q.metaboliteStyle
            continue;
        end
        if ~chainsCompatible(x, q.optChains{assignment(k)})
            v = v + 1;
        end
    end
end
end

function key = keyOf(parts, assignment)
% The chain configurations of the participants with the most chains, as a sorted text.
width = 0;
configs = {};
for i = 1:numel(parts)
    if ~ismember(parts(i).kind, {'lipid', 'fatty_acid'})
        continue;
    end
    chains = parts(i).optChains{assignment(i)};
    n = nnz(~cellfun(@isempty, chains));
    text = strjoin(chains, ';');
    if n > width
        width = n;
        configs = {text};
    elseif n == width && ~ismember(text, configs)
        configs{end+1} = text; %#ok<AGROW>
    end
end
key = normaliseKey(configs);
end

function chosen = selectSolutions(st, rxnId, rxnName, parts, solutions)
% One expansion per configuration of the widest participant, the fewest violations first.
for i = 1:numel(parts)
    parts(i).metaboliteStyle = false;
    if parts(i).clsIdx > 0
        parts(i).metaboliteStyle = strcmp(st.config.classes(parts(i).clsIdx).nameStyle, 'metabolite');
    end
end
% Stage 1: for the same substrates, keep the products that keep chain positions best.
substrates = find([parts.coeff] < 0);
inputKeys = cell(size(solutions, 1), 1);
for r = 1:size(solutions, 1)
    inputKeys{r} = sprintf('%d,', solutions(r, substrates));
end
[~, ~, g] = unique(inputKeys, 'stable');
viol = zeros(size(solutions, 1), 1);
for r = 1:size(solutions, 1)
    viol(r) = violationCount(parts, solutions(r, :));
end
keepMask = false(size(solutions, 1), 1);
for k = 1:max(g)
    members = find(g == k)';
    keepMask(members(viol(members) == min(viol(members)))) = true;
end
kept = solutions(keepMask, :);
keptViol = viol(keepMask);
% Stage 2: one expansion per configuration of the widest participant.
keys = cell(size(kept, 1), 1);
for r = 1:size(kept, 1)
    keys{r} = keyOf(parts, kept(r, :));
end
[uniqueKeys, ~, g2] = unique(keys, 'stable');
chosen = zeros(0, numel(parts));
for k = 1:numel(uniqueKeys)
    members = find(g2 == k)';
    same = members(keptViol(members) == min(keptViol(members)));
    % the order of the equal solutions is that of the search, which follows the order of the
    % model; sorting them by their chains makes 'first' the same for every ordering
    texts = cell(1, numel(same));
    for s = 1:numel(same)
        items = arrayfun(@(i) [parts(i).met '=' strjoin(parts(i).optChains{kept(same(s), i)}, ';')], ...
            1:numel(parts), 'UniformOutput', false);
        texts{s} = strjoin(sort(items), '|');
    end
    [~, order] = sort(texts);
    same = same(order);
    allowed = max(1, nnz(strcmp(st.rowKey, [rxnId '#' uniqueKeys{k}])));
    if numel(same) > allowed
        if strcmp(st.ambiguity, 'strict')
            shown = cell(1, min(3, numel(same)));
            for s = 1:numel(shown)
                texts = arrayfun(@(i) strjoin(parts(i).optChains{kept(same(s), i)}, ';'), ...
                    1:numel(parts), 'UniformOutput', false);
                shown{s} = strjoin(texts, ' | ');
            end
            error('slimer:ambiguous', ['%s (%s): %d expansions for the configuration %s, ' ...
                'for example %s; resolve it in exceptions.tsv or use ambiguity ''first'''], ...
                rxnId, rxnName, numel(same), uniqueKeys{k}, strjoin(shown, '; '));
        end
        same = same(1:allowed);
    end
    chosen = [chosen; kept(same, :)]; %#ok<AGROW>
end
end

function chosen = mappedSolutions(rxnId, parts, solutions, rows)
chosen = zeros(0, numel(parts));
for r = 1:numel(rows)
    wantedIds = {};
    wantedChains = {};
    for item = strsplit(rows(r).mapping, ',')
        kv = strtrim(strsplit(item{1}, '=', 'CollapseDelimiters', false));
        wantedIds{end+1} = kv{1}; %#ok<AGROW>
        if numel(kv) > 1
            wantedChains{end+1} = chainsFromText(kv{2}); %#ok<AGROW>
        else
            wantedChains{end+1} = {}; %#ok<AGROW>
        end
    end
    match = true(size(solutions, 1), 1);
    for i = 1:numel(parts)
        w = find(strcmp(wantedIds, parts(i).met), 1);
        if isempty(w)
            continue;
        end
        optionMatches = cellfun(@(c) isequal(c, wantedChains{w}), parts(i).optChains);
        match = match & optionMatches(solutions(:, i))';
    end
    if ~any(match)
        error('slimer:noMatch', ['the mapping of %s in exceptions.tsv matches no balanced ' ...
            'configuration: %s'], rxnId, rows(r).mapping);
    end
    for s = find(match)'
        if ~ismember(solutions(s, :), chosen, 'rows')
            chosen(end+1, :) = solutions(s, :); %#ok<AGROW>
        end
    end
end
end

function e = expandOne(st, model, j, parts, assignment)
% The stoichiometry of one expanded reaction.
partIds = {parts.met};
inPart = ismember(model.mets, partIds);
col = model.S(:, j);
ids = model.mets((col ~= 0) & ~inPart);
coeffs = full(col((col ~= 0) & ~inPart));
ids = ids(:)';
coeffs = coeffs(:)';
for i = 1:numel(parts)
    p = parts(i);
    chains = p.optChains{assignment(i)};
    switch p.kind
        case 'lipid'
            s = st.config.species(st.speciesKey([st.config.classes(p.clsIdx).name '|' p.comp '|' ...
                strjoin(chains, ';')]));
            metId = speciesId(st, s);
        case {'acyl_coa', 'fatty_acid'}
            metId = p.ids{strcmp(p.labels, chains{1})};
        otherwise
            metId = p.met;
    end
    ids{end+1} = metId; %#ok<AGROW>
    coeffs(end+1) = full(model.S(strcmp(model.mets, p.met), j)); %#ok<AGROW>
end
[ids, ~, g] = unique(ids, 'stable');
coeffs = accumarray(g(:), coeffs(:))';
items = {};
for i = 1:numel(parts)
    p = parts(i);
    if strcmp(p.kind, 'fixed')
        continue;
    end
    items{end+1} = [p.met '=' strjoin(p.optChains{assignment(i)}, ';')]; %#ok<AGROW>
end
e = struct('stoichIds', {ids}, 'stoichCoeffs', coeffs, 'key', keyOf(parts, assignment), ...
    'participants', normaliseKey(items), 'parent', '', 'rowIdx', 0, 'id', '');
end

%% Species and layer -------------------------------------------------------------------------------
function [model, ids] = makeSpecies(st, model)
cfg = st.config;
add = struct('mets', {{}}, 'metNames', {{}}, 'compartments', {{}}, 'metFormulas', {{}}, ...
    'metCharges', []);
for i = 1:numel(cfg.species)
    s = cfg.species(i);
    if strcmp(s.lipidClass, st.faClass)
        continue;
    end
    cls = cfg.classes(strcmp(st.classNames, s.lipidClass));
    parent = find(strcmp(model.mets, s.parentMet), 1);
    charge = model.metCharges(parent);
    if isnan(charge)
        charge = 0;
    end
    name = s.name;
    if isempty(name)
        name = speciesName(cls, s.chains);
    end
    formula = s.formula;
    if isempty(formula)
        formula = formulaChains(cls.formula, s.chains(~cellfun(@isempty, s.chains)), 'specific');
    end
    add.mets{end+1, 1} = speciesId(st, s);
    add.metNames{end+1, 1} = name;
    add.compartments{end+1, 1} = s.comp;
    add.metFormulas{end+1, 1} = formula;
    add.metCharges(end+1, 1) = charge;
end
ids = add.mets';
if ~isempty(ids)
    model = addMets(model, add, false);
end
end

function [model, targets] = makeBackbones(st, model)
cfg = st.config;
targets = {};
names = {};
formulas = {};
for i = 1:numel(cfg.unexpanded)
    cls = cfg.classes(strcmp(st.classNames, cfg.unexpanded(i).lipidClass));
    targets{end+1} = cfg.unexpanded(i).met; %#ok<AGROW>
    names{end+1} = [cls.name ' backbone']; %#ok<AGROW>
    formulas{end+1} = cls.backboneFormula; %#ok<AGROW>
end
for i = 1:numel(cfg.classes)
    cls = cfg.classes(i);
    if isempty(cls.backboneMet)
        continue;
    end
    for id = unique({cls.backboneMet, cls.biomassMet}, 'stable')
        targets{end+1} = id{1}; %#ok<AGROW>
        names{end+1} = [cls.name ' backbone']; %#ok<AGROW>
        formulas{end+1} = cls.backboneFormula; %#ok<AGROW>
    end
end
for i = 1:numel(targets)
    k = find(strcmp(model.mets, targets{i}), 1);
    if isempty(k)
        error('slimer:missingId', 'the model has no metabolite ''%s''', targets{i});
    end
    model.metNames{k} = names{i};
    model.metFormulas{k} = formulas{i};
    model.metCharges(k) = 0;
end
end

function model = addExpansions(st, model, parents, parentAttr, expansions)
cfg = st.config;
n = numel(expansions);
if n == 0
    return;
end
if numel(unique({expansions.id})) < n || any(ismember({expansions.id}, model.rxns))
    error('slimer:duplicateId', 'the expanded reactions do not have unique ids');
end
add = struct('rxns', {{expansions.id}'}, 'mets', {cell(n, 1)}, 'stoichCoeffs', {cell(n, 1)}, ...
    'rxnNames', {cell(n, 1)}, 'lb', zeros(n, 1), 'ub', zeros(n, 1));
optional = {'subSystems', 'grRules', 'rxnNotes', 'eccodes', 'rxnReferences', 'rxnMiriams'};
for f = optional
    if isfield(parentAttr, f{1})
        add.(f{1}) = cell(n, 1);
    end
end
if isfield(parentAttr, 'rxnConfidenceScores')
    add.rxnConfidenceScores = zeros(n, 1);
end
for i = 1:n
    e = expansions(i);
    p = find(strcmp(parents, e.parent), 1);
    add.mets{i} = e.stoichIds;
    add.stoichCoeffs{i} = e.stoichCoeffs;
    name = parentAttr.rxnNames{p};
    if e.rowIdx > 0
        row = cfg.reactions(e.rowIdx);
        add.rxnNames{i} = row.name;
    else
        add.rxnNames{i} = sprintf('%s (%s)', name, e.key);
    end
    add.lb(i) = parentAttr.lb(p);
    add.ub(i) = parentAttr.ub(p);
    for f = optional
        if isfield(parentAttr, f{1})
            add.(f{1}){i} = parentAttr.(f{1}){p};
        end
    end
    if isfield(parentAttr, 'grRules') && e.rowIdx > 0 && ~isempty(cfg.reactions(e.rowIdx).gpr)
        add.grRules{i} = cfg.reactions(e.rowIdx).gpr;
    end
    if isfield(parentAttr, 'rxnConfidenceScores')
        add.rxnConfidenceScores(i) = parentAttr.rxnConfidenceScores(p);
    end
    if e.rowIdx > 0 && ~isempty(cfg.reactions(e.rowIdx).note) && isfield(add, 'rxnNotes')
        add.rxnNotes{i} = cfg.reactions(e.rowIdx).note;
    end
end
model = addRxns(model, add, 'allowNewGenes', true);
model = setExactCoefficients(model, add.rxns, add.mets, add.stoichCoeffs);
end

function [model, splitCount] = addLayer(st, model, speciesIds)
cfg = st.config;
layer = cfg.slimeLayer;
cond = st.condition;
% H+ per compartment: the last metabolite named H+ of the compartment
hplus = containers.Map('KeyType', 'char', 'ValueType', 'char');
for k = find(strcmp(model.metNames, 'H+'))'
    hplus(model.comps{model.metComps(k)}) = model.mets{k};
end
cNames = containers.Map(model.comps, model.comps);
if isfield(model, 'compNames') && numel(model.compNames) == numel(model.comps)
    cNames = containers.Map(model.comps, model.compNames);
end

% split reactions (before the backbone and chain metabolites exist: they are added with the
% layer, and the split reactions need their ids only)
nChains = numel(cfg.chains);
chainMetIds = {cfg.chains.chainMet};
addMetsStruct = struct('mets', {{layer.backbone_met; layer.chain_met}}, ...
    'metNames', {{'lipid backbone'; 'lipid chain'}}, 'compartments', {{'c'; 'c'}}, ...
    'metFormulas', {{''; ''}}, 'metCharges', [0; 0]);
for i = 1:nChains
    addMetsStruct.mets{end+1, 1} = cfg.chains(i).chainMet;
    addMetsStruct.metNames{end+1, 1} = sprintf('C%s chain', cfg.chains(i).label);
    addMetsStruct.compartments{end+1, 1} = 'c';
    addMetsStruct.metFormulas{end+1, 1} = cfg.chains(i).formula;
    addMetsStruct.metCharges(end+1, 1) = 0;
end
model = addMets(model, addMetsStruct, false);

rxns = struct('id', {}, 'name', {}, 'subsystem', {}, 'mets', {}, 'coeffs', {}, 'lb', {}, 'ub', {}, ...
    'confidence', {}, 'note', {});
splitNote = 'pseudo-reaction part of the SLIMEr formalism (PR #112); units in mg/gDWh';
splitCount = 0;
for i = 1:numel(cfg.species)
    s = cfg.species(i);
    if ~isSplit(st, s)
        continue;
    end
    cls = cfg.classes(strcmp(st.classNames, s.lipidClass));
    if strcmp(s.lipidClass, st.faClass)
        metId = s.metId;
    else
        metId = speciesId(st, s);
    end
    k = find(strcmp(model.mets, metId), 1);
    formula = model.metFormulas{k};
    ids = {metId, cls.backboneMet};
    coeffs = [-1, round(formulaMass(formulaCounts(formula)) / 1000, 9)];
    occupied = s.chains(~cellfun(@isempty, s.chains));
    for label = unique(occupied, 'stable')
        chain = cfg.chains(strcmp({cfg.chains.label}, label{1}));
        count = nnz(strcmp(occupied, label{1}));
        ids{end+1} = chain.chainMet; %#ok<AGROW>
        coeffs(end+1) = count * round(formulaMass(formulaCounts(chain.formula)) / 1000, 9); %#ok<AGROW>
    end
    charge = model.metCharges(k);
    if ~isnan(charge) && charge ~= 0
        comp = model.comps{model.metComps(k)};
        if ~isKey(hplus, comp)
            error('slimer:noProton', 'no H+ in [%s] for the split of %s', comp, metId);
        end
        ids{end+1} = hplus(comp); %#ok<AGROW>
        coeffs(end+1) = charge; %#ok<AGROW>
    end
    comp = model.comps{model.metComps(k)};
    rxns(end+1) = struct('id', splitId(st, s), ...
        'name', sprintf('%s [%s] SLIME rxn', model.metNames{k}, cNames(comp)), ...
        'subsystem', 'SLIME reaction', 'mets', {ids}, 'coeffs', coeffs, 'lb', 0, 'ub', 1000, ...
        'confidence', 1, 'note', splitNote); %#ok<AGROW>
    splitCount = splitCount + 1;
end

% pseudoreactions of the layer
backboneIds = {layer.backbone_met};
backboneCoeffs = 1;
for i = 1:numel(cfg.classes)
    cls = cfg.classes(i);
    if isempty(cls.biomassMet)
        continue;
    end
    grams = abundanceValue(cfg.classAbundance, cls.name, cond);
    if isnan(grams)
        error('slimer:missingAbundance', 'no abundance of ''%s'' for condition ''%s''', cls.name, cond);
    end
    backboneIds{end+1} = cls.biomassMet; %#ok<AGROW>
    if cls.positions == 0
        % a real metabolite in mmol: g/gDW divided by the molar mass
        backboneCoeffs(end+1) = -grams / (formulaMass(formulaCounts(cls.formula)) / 1000); %#ok<AGROW>
    else
        backboneCoeffs(end+1) = -grams; %#ok<AGROW>
    end
end
chainIds = {layer.chain_met};
chainCoeffs = 1;
for i = 1:nChains
    value = abundanceValue(cfg.chainAbundance, cfg.chains(i).label, cond);
    if isnan(value)
        error('slimer:missingAbundance', 'no abundance of chain ''%s'' for condition ''%s''', ...
            cfg.chains(i).label, cond);
    end
    chainIds{end+1} = cfg.chains(i).chainMet; %#ok<AGROW>
    chainCoeffs(end+1) = -value; %#ok<AGROW>
end
mk = @(id, name, sub, mets, coeffs, lb, ub, conf, note) struct('id', id, 'name', name, ...
    'subsystem', sub, 'mets', {mets}, 'coeffs', coeffs, 'lb', lb, 'ub', ub, ...
    'confidence', conf, 'note', note);
rxns(end+1) = mk(layer.backbone_rxn, 'lipid backbone pseudoreaction', 'SLIME reaction', ...
    backboneIds, backboneCoeffs, 0, 1000, 1, splitNote);
rxns(end+1) = mk(layer.chain_rxn, 'lipid chain pseudoreaction', 'SLIME reaction', ...
    chainIds, chainCoeffs, 0, 1000, 1, splitNote);
rxns(end+1) = mk(layer.backbone_exchange, 'lipid backbone exchange', 'Exchange reaction', ...
    {layer.backbone_met}, -1, 0, 0, NaN, splitNote);
rxns(end+1) = mk(layer.chain_exchange, 'lipid chain exchange', 'Exchange reaction', ...
    {layer.chain_met}, -1, 0, 0, NaN, splitNote);

n = numel(rxns);
add = struct('rxns', {{rxns.id}'}, 'rxnNames', {{rxns.name}'}, 'mets', {{rxns.mets}'}, ...
    'stoichCoeffs', {{rxns.coeffs}'}, 'lb', [rxns.lb]', 'ub', [rxns.ub]', ...
    'subSystems', {cellfun(@(x) {x}, {rxns.subsystem}', 'UniformOutput', false)});
if isfield(model, 'grRules')
    add.grRules = repmat({''}, n, 1);
end
if isfield(model, 'rxnNotes')
    add.rxnNotes = {rxns.note}';
end
if isfield(model, 'rxnConfidenceScores')
    add.rxnConfidenceScores = [rxns.confidence]';
end
model = addRxns(model, add);
model = setExactCoefficients(model, add.rxns, add.mets, add.stoichCoeffs);
end

function model = setMerge(st, model)
cfg = st.config;
layer = cfg.slimeLayer;
j = find(strcmp(model.rxns, cfg.pooledBiomassRxn), 1);
model.S(:, j) = 0;
model.S(strcmp(model.mets, layer.lipid_met), j) = 1;
model.S(strcmp(model.mets, layer.backbone_met), j) = -1;
model.S(strcmp(model.mets, layer.chain_met), j) = -1;
model.rxnNames{j} = 'lipid pseudoreaction - merge';
model.lb(j) = 0;
model.ub(j) = 1000;
if isfield(model, 'rev')
    model.rev(j) = 0;
end
end

function model = setSboTerms(st, model, speciesIds, backboneTargets)
% SBO terms of the objects that slimer creates or renames, as in the Python implementation:
% species SBO:0000247, backbone and chain metabolites SBO:0000649, SLIME reactions SBO:0000395
% and the exchanges of the layer SBO:0000632. They are stored as MIRIAM annotations.
if ~isfield(model, 'metMiriams') || ~isfield(model, 'rxnMiriams')
    return;
end
cfg = st.config;
layer = cfg.slimeLayer;
metIds = unique([backboneTargets, {layer.backbone_met, layer.chain_met}, {cfg.chains.chainMet}], 'stable');
splitIds = {};
for i = 1:numel(cfg.species)
    if isSplit(st, cfg.species(i))
        splitIds{end+1} = splitId(st, cfg.species(i)); %#ok<AGROW>
    end
end
model = editMiriam(model, 'met', speciesIds, 'sbo', 'SBO:0000247', 'replace');
model = editMiriam(model, 'met', metIds, 'sbo', 'SBO:0000649', 'replace');
model = editMiriam(model, 'rxn', [splitIds, {layer.backbone_rxn, layer.chain_rxn}], 'sbo', ...
    'SBO:0000395', 'replace');
model = editMiriam(model, 'rxn', {layer.backbone_exchange, layer.chain_exchange}, 'sbo', ...
    'SBO:0000632', 'replace');
end

function code = chainCode(chains, config)
% chainCode  Id code of a chain configuration, for example {'16:0','18:1'} gives '160_181'.
%
% An unoccupied position gives '0'. A chain takes the code of its entry in the config when it
% has one, otherwise two digits for the carbons and the number of double bonds.

parts = cell(1, numel(chains));
for i = 1:numel(chains)
    label = chains{i};
    if isempty(label)
        parts{i} = '0';
        continue;
    end
    k = find(strcmp({config.chains.label}, label), 1);
    if ~isempty(k) && ~isempty(config.chains(k).code)
        parts{i} = config.chains(k).code;
    else
        n = sscanf(label, '%d:%d');
        parts{i} = sprintf('%02d%d', n(1), n(2));
    end
end
code = strjoin(parts, '_');
end

function tf = chainsCompatible(x, y)
% chainsCompatible  Whether the configuration with fewer chains keeps its chains at their
% positions in the other one.
if nnz(~cellfun(@isempty, x)) > nnz(~cellfun(@isempty, y))
    [x, y] = deal(y, x);
end
tf = true;
for i = 1:numel(x)
    if ~isempty(x{i}) && (i > numel(y) || ~strcmp(y{i}, x{i}))
        tf = false;
        return;
    end
end
end

function model = setExactCoefficients(model, rxnIds, metsOfRxn, coeffsOfRxn)
% addRxns writes the coefficients through an equation text, which keeps only some digits.
% The added reactions get the coefficients as they are.
[~, rxnIdx] = ismember(rxnIds, model.rxns);
for i = 1:numel(rxnIds)
    [~, metIdx] = ismember(metsOfRxn{i}, model.mets);
    model.S(:, rxnIdx(i)) = 0;
    model.S(metIdx, rxnIdx(i)) = coeffsOfRxn{i}(:);
end
end
