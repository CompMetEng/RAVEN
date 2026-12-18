function model = setLipidComposition(model, config, condition)
% setLipidComposition  Set the lipid composition of a pooled model from the abundances of a condition.
%
% A new lipidomics dataset is a new column in class_abundance.tsv and chain_abundance.tsv of the
% config; this writes it into the pooled model. Two things in the model depend on the condition:
%
% - the pooling reactions: each converts the chain-specific acyl-CoA or fatty acid
%   metabolites of a compartment into the pooled one at the molar ratio of the chains in
%   chain_abundance.tsv, renormalised over the chains the compartment has;
% - the lipid pseudoreaction: each class in biomass takes abundance / mean species molar mass
%   mmol per gDW. The mean species molar mass is the class formula without R plus one mean R
%   per acyl position, weighted by the molar chain ratio of all chains. A class without
%   chains (ergosterol) takes its abundance divided by its molar mass.
%
% The Python counterpart is raven_toolbox.lipids.set_lipid_composition.
%
% Parameters
% ----------
% model : struct
%     pooled RAVEN model.
% config : struct
%     lipid config from readLipidConfig.
% condition : char, optional
%     condition column of the abundance tables (default: config.defaultCondition).
%
% Returns
% -------
% model : struct
%     the model with the pooling reactions and the lipid pseudoreaction of the condition.
%
% Examples
% --------
%     config = readLipidConfig('data/yeastgem/config.yml');
%     model = setLipidComposition(model, config, 'REF');
%
% See also
% --------
% readLipidConfig, chainFractions

if nargin < 3 || isempty(condition)
    condition = config.defaultCondition;
end
fraction = chainFractions(config, condition);
labels = {config.chains.label};

for p = 1:numel(config.pools)
    pool = config.pools(p);
    rxnIdx = findOne(model.rxns, pool.rxn, 'reaction');
    pooledIdx = findOne(model.mets, pool.met, 'metabolite');
    members = find(model.S(:, rxnIdx) < 0);
    share = zeros(numel(members), 1);
    for i = 1:numel(members)
        chainIdx = chainOfMet(config.chains, pool.kind, model.mets{members(i)});
        share(i) = fraction(chainIdx);
    end
    model.S(:, rxnIdx) = 0;
    model.S(members, rxnIdx) = -share / sum(share);
    model.S(pooledIdx, rxnIdx) = 1;
end

layer = config.slimeLayer;
rxnIdx = findOne(model.rxns, config.pooledBiomassRxn, 'reaction');
lipidIdx = findOne(model.mets, layer.lipid_met, 'metabolite');
column = zeros(numel(model.mets), 1);
column(lipidIdx) = 1;
for i = 1:numel(config.classes)
    cls = config.classes(i);
    if isempty(cls.biomassMet)
        continue;
    end
    value = abundanceValue(config.classAbundance, cls.name, condition);
    if isnan(value)
        error('setLipidComposition:missingAbundance', ...
            'no abundance of class ''%s'' for condition ''%s''', cls.name, condition);
    end
    counts = formulaCounts(cls.formula);
    if cls.positions == 0
        mw = formulaMass(counts);
    else
        mw = meanSpeciesMass(counts, labels, fraction);
    end
    column(findOne(model.mets, cls.biomassMet, 'metabolite')) = -value / (mw / 1000);
end
model.S(:, rxnIdx) = column;
end

function idx = findOne(ids, id, kind)
idx = find(strcmp(ids, id), 1);
if isempty(idx)
    error('setLipidComposition:missingId', 'the model has no %s ''%s''', kind, id);
end
end

function chainIdx = chainOfMet(chains, kind, metId)
field = 'acylCoa';
if strcmp(kind, 'fatty_acid')
    field = 'fattyAcid';
end
chainIdx = [];
for i = 1:numel(chains)
    if any(strcmp(chains(i).(field), metId))
        chainIdx = i;
        return;
    end
end
error('setLipidComposition:unknownChainMet', ...
    'metabolite %s of a pooling reaction is not a %s metabolite of any chain', metId, kind);
end

function mw = meanSpeciesMass(counts, labels, fraction)
% Mass of the class formula without R plus one mean R per acyl position.
meanR = 0;
for i = 1:numel(labels)
    n = sscanf(labels{i}, '%d:%d');   % the alkyl part R of C:D is C(C-1) H(2(C-1)+1-2D)
    meanR = meanR + fraction(i) * formulaMass(struct('C', n(1) - 1, 'H', 2 * (n(1) - 1) + 1 - 2 * n(2)));
end
nR = 0;
if isfield(counts, 'R')
    nR = counts.R;
end
mw = formulaMass(counts) + nR * meanR;
end
