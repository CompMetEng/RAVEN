function subGraphs=getAllSubGraphs(model)
% getAllSubGraphs  Get all metabolic subgraphs in a model.
%
% Two metabolites are connected if they share a reaction.
%
% Parameters
% ----------
% model : struct
%     a model structure.
%
% Returns
% -------
% subGraphs : logical
%     a logical matrix with one row per metabolite and one column per
%     subgraph. An element is true if the metabolite belongs to the
%     subgraph. The columns are ordered by decreasing subgraph size.
%
% Examples
% --------
%     subGraphs = getAllSubGraphs(model);

%Metabolites are connected through reactions. This is not a bipartite graph
%with the reactions. The signs of the coefficients are left out, since the
%terms of a pair of metabolites could cancel
isUsed=double(model.S~=0);
G=isUsed*isUsed'~=0;
bins=conncomp(graph(G,'omitselfloops'));
subGraphs=bins(:)==1:max([bins 0]);

[~, I]=sort(sum(subGraphs,1),'descend');
subGraphs=subGraphs(:,I);
end
