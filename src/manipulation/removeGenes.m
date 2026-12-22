function reducedModel = removeGenes(model,genesToRemove,varargin)
% removeGenes  Delete a set of genes from a model.
%
% Parameters
% ----------
% model : struct
%     a model structure.
% genesToRemove : cell or logical or double
%     either a cell array of gene IDs, a logical vector with the same number
%     of elements as genes in the model, or a vector of indexes to remove.
%
% Name-Value Arguments
% --------------------
% removeUnusedMets : logical
%     remove metabolites that no remaining reaction uses (default false).
% removeBlockedRxns : logical
%     remove reactions that cannot carry flux after the genes are deleted.
%     When false, the bounds of these reactions are set to 0 (default false).
% standardizeRules : logical
%     write the gene rules in the standard format (default true).
%
% Returns
% -------
% reducedModel : struct
%     an updated model structure. Genes in genesToRemove that are not in the
%     model are ignored. When none of them is in the model, no gene, reaction
%     or bound changes (with standardizeRules true the gene rules are still
%     written in the standard format). Otherwise, besides genesToRemove, every
%     gene that no remaining reaction used before the removal is deleted as
%     well, also when it was not requested (for example a gene that no
%     reaction uses). A gene that only occurs in a rule part removed with
%     another gene stays, because the reaction used it before the removal
%     (for example G3 in (G1 and G3) or G2 after removing G1). A gene also
%     stays when its reaction remains, even if that reaction is blocked
%     (removeBlockedRxns false), such as the other subunit of a complex that
%     lost one. A reaction with a rule that cannot be parsed is not changed,
%     and a warning is given.
%
% Examples
% --------
%     reducedModel = removeGenes(model, genesToRemove, removeUnusedMets, ...
%                        removeBlockedRxns, standardizeRules);

p=parseRAVENargs(varargin, {'removeUnusedMets',false; 'removeBlockedRxns',false; 'standardizeRules',true});
removeUnusedMets=p.removeUnusedMets;
removeBlockedRxns=p.removeBlockedRxns;
standardizeRules=p.standardizeRules;
%Format grRules and rxnGeneMatrix:
if standardizeRules || ~isfield(model,'rxnGeneMat')
    [model.grRules,model.rxnGeneMat]=standardizeGrRules(model,true);
end
reducedModel = model;
%Only remove genes that are actually in the model
if ~(islogical(genesToRemove) || isnumeric(genesToRemove))
    genesToRemove=convertCharArray(genesToRemove);
    genesToRemove=genesToRemove(ismember(genesToRemove,model.genes));
end
if isempty(genesToRemove)
    return
end
indexesToRemove = getIndexes(model,genesToRemove,'genes');
if isempty(indexesToRemove)
    return
end
genes = model.genes(indexesToRemove);
isBlocked = false(numel(model.rxns),1);
isChanged = false(numel(model.rxns),1);
for i = find(any(model.rxnGeneMat(:,indexesToRemove),2))'
    if isempty(model.grRules{i})
        continue
    end
    try
        tree = parseGrRule(model.grRules{i});
    catch ME
        if ~strcmp(ME.identifier,'RAVEN:badGrRule')
            rethrow(ME)
        end
        warning('RAVEN:warning','The grRule of %s cannot be parsed. The rule and the bounds of this reaction are not changed, although it contains a gene that is removed.',model.rxns{i})
        continue
    end
    tree = pruneGenes(tree,genes,model.genes);
    isBlocked(i) = isempty(tree);
    isChanged(i) = true;
    reducedModel.grRules{i} = grRuleToString(tree);
end
%The other genes of a complex that is lost stay in the model
reducedModel.rxnGeneMat(:,indexesToRemove) = 0;
%Delete or block the reactions that cannot carry flux:
if removeBlockedRxns
    reducedModel = removeReactions(reducedModel,find(isBlocked),removeUnusedMets,true);
    isChanged(isBlocked) = [];
else
    reducedModel = removeReactions(reducedModel,[],removeUnusedMets,true);
    reducedModel.lb(isBlocked) = 0;
    reducedModel.ub(isBlocked) = 0;
end
%Format grRules and rxnGeneMatrix after all modifications
if any(isChanged)
    changedModel.rxns = reducedModel.rxns(isChanged);
    changedModel.genes = reducedModel.genes;
    changedModel.grRules = reducedModel.grRules(isChanged);
    [grRules,rxnGeneMat] = standardizeGrRules(changedModel,true);
    reducedModel.rxnGeneMat(isChanged,:) = rxnGeneMat;
    if standardizeRules
        reducedModel.grRules(isChanged) = grRules;
    end
end
end

function node = pruneGenes(node,toRemove,modelGenes)
%Remove genes from the tree, returning [] when nothing is left that can
%catalyse the reaction.
if isempty(node)
    node = [];
    return
end
switch node.type
    case 'gene'
        %As in standardizeGrRules, case is ignored for an id that is not in the model
        if any(strcmp(node.id,toRemove)) || (any(strcmpi(node.id,toRemove)) && ~any(strcmp(node.id,modelGenes)))
            node = [];
        end
    case 'and'
        %A complex missing any subunit cannot form at all.
        for k = 1:numel(node.children)
            node.children{k} = pruneGenes(node.children{k},toRemove,modelGenes);
            if isempty(node.children{k})
                node = [];
                return
            end
        end
    case 'or'
        node.children = cellfun(@(c) pruneGenes(c,toRemove,modelGenes),node.children,'UniformOutput',false);
        node.children(cellfun(@isempty,node.children)) = [];
        if isempty(node.children)
            node = [];
        elseif isscalar(node.children)
            node = node.children{1};
        end
end
end
