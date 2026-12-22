function [genes,rxnGeneMat] = getGenesFromGrRules(grRules, varargin)
% getGenesFromGrRules  Extract gene list and rxnGeneMat from grRules array.
%
% Parameters
% ----------
% grRules : cell
%     a cell array of model grRules, from which a list of genes is to be
%     extracted. Boolean operators can be text ("and", "or", in any case) or
%     symbolic ("&", "|"), with a space or a bracket between operators and
%     gene names or IDs.
%
% Name-Value Arguments
% --------------------
% originalGenes : cell
%     the original gene list from the model. If supplied, the genes parsed
%     from grRules must match it as a set, otherwise an error is thrown, and
%     the returned genes list follows the order of originalGenes.
%
% Returns
% -------
% genes : cell
%     a unique, sorted list of all gene IDs that appear in grRules (in the
%     order of originalGenes when supplied).
% rxnGeneMat : double
%     (optional) a sparse binary matrix indicating which genes participate in
%     each reaction, where rows correspond to reactions (entries in grRules)
%     and columns correspond to genes. Only computed when requested.
%
% Examples
% --------
%     [genes, rxnGeneMat] = getGenesFromGrRules(grRules, originalGenes);


% handle input arguments
p=parseRAVENargs(varargin, {'originalGenes',[]});
originalGenes=p.originalGenes;

% A gene is every word that is not an operator, as in parseGrRule. A genome-scale
% model repeats many rules, so each distinct rule is read once.
grRules=grRules(:);
grRules(cellfun(@isempty,grRules))={''};
[uniqueRules,~,ruleIndex]=unique(cellfun(@char,grRules,'UniformOutput',false));
operators={'and','or','&','|','&&','||'};
rxnGenes=cell(1,numel(uniqueRules));
for i=1:numel(uniqueRules)
    words=unique(regexp(uniqueRules{i},'[^\s()]+','match'));
    rxnGenes{i}=reshape(words(~ismember(lower(words),operators)),1,[]);
end

% construct new gene list
allGenes = [cell(1,0),rxnGenes{:}];
genes = unique(allGenes(:));

if ~isempty(originalGenes)
    if ~isequal(sort(originalGenes), sort(genes))
        error('The grRules and original gene list are inconsistent!');
    else
        genes = originalGenes;
    end
end

% construct new rxnGeneMat (if requested), first for the distinct rules
if nargout > 1
    nGenes = cellfun(@numel,rxnGenes(:));
    [~,geneIndex] = ismember(allGenes,genes);
    rowIndex = repelem((1:numel(uniqueRules))',nGenes);
    rxnGeneMat = sparse(rowIndex(:),geneIndex(:),1,numel(uniqueRules),numel(genes));
    rxnGeneMat = rxnGeneMat(ruleIndex,:);
end
end
