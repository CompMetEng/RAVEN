function closed=closedRxnsWithoutGenes(model,ruleTrees,geneIndexes)
% closedRxnsWithoutGenes  Find the reactions that no enzyme is left for.
%
% Parameters
% ----------
% model : struct
%     a model structure.
% ruleTrees : cell
%     the parsed gene rules of all reactions, from parseGrRule.
% geneIndexes : double
%     indexes of the genes that are deleted together.
%
% Returns
% -------
% closed : double
%     indexes of the reactions whose gene rule is false without the genes. A
%     reaction without gene rule is never closed.

rxns=find(any(model.rxnGeneMat(:,geneIndexes)~=0,2));
isClosed=false(numel(rxns),1);
for i=1:numel(rxns)
    tree=ruleTrees{rxns(i)};
    isClosed(i)=~isempty(tree) && ~isTrueWithout(tree,model.genes(geneIndexes));
end
closed=rxns(isClosed);
end

function tf=isTrueWithout(node,genes)
switch node.type
    case 'gene'
        tf=~any(strcmp(node.id,genes));
    case 'and'
        tf=all(cellfun(@(child) isTrueWithout(child,genes),node.children));
    otherwise
        tf=any(cellfun(@(child) isTrueWithout(child,genes),node.children));
end
end
