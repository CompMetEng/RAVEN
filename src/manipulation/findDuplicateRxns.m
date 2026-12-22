function pairs = findDuplicateRxns(model, varargin)
% findDuplicateRxns  Find reactions that share identical stoichiometry.
%
% Only the stoichiometry is compared; bounds, GPRs and annotations are ignored. With
% the default ignoreDirection, A→B and B→A are duplicates. The pairs identify
% reactions that could be merged (contractModel merges duplicate reactions).
%
% Parameters
% ----------
% model : struct
%     a model structure.
%
% Name-Value Arguments
% --------------------
% ignoreDirection : logical
%     true to treat A→B and B→A as duplicates (default true).
%
% Returns
% -------
% pairs : double
%     Nx2 numeric array of reaction-index pairs (i, j) where reactions i
%     and j share the same (possibly negated) stoichiometry, with i < j.
%     Empty if the model has no duplicates.
%
% Examples
% --------
%     pairs = findDuplicateRxns(model);
%     pairs = findDuplicateRxns(model, false);

p=parseRAVENargs(varargin, {'ignoreDirection',true});
ignoreDirection=p.ignoreDirection;

S=model.S;
if ignoreDirection
    % Canonical form: turn the reactions whose first nonzero coefficient is
    % negative, so that A->B and B->A have the same column.
    [~,rxnIdx,coeffs]=find(S);
    [withMets,firstEntry]=unique(rxnIdx(:),'first');
    directions=ones(size(S,2),1);
    directions(withMets)=sign(coeffs(firstEntry));
    S=S*sparse(1:numel(directions),1:numel(directions),directions);
end

[~,~,ic]=unique(S','rows');  % ic(i) = group label for reaction i

% Reactions ordered by group; every run of equal labels is a set of duplicates
[labels,members]=sort(ic(:));
groupStart=find([true;diff(labels)~=0]);
groupSize=diff([groupStart;numel(labels)+1]);
groupPairs={zeros(0,2)};
for g=find(groupSize>1)'
    groupPairs{end+1,1}=nchoosek(members(groupStart(g)+(0:groupSize(g)-1)),2); %#ok<AGROW>
end
pairs=sortrows(vertcat(groupPairs{:}));
end
