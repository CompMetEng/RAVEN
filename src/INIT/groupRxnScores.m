function newRxnScores = groupRxnScores(model, origRxnScores, origRxnIds, groupIds, origRxnsToZero)
% groupRxnScores
% Sums the reaction scores of all reactions that were merged into one by the
% linear merge.
%
% model          The model with linearly merged rxns.
% origRxnScores  The rxnScores from the model before the linear merge.
% origRxnIds     The rxn ids of the model before the linear merge.
% groupIds       The groupIds vector output from linearMerge.
%                There is one integer for each rxn in origRxnIds. 0 means
%                the reaction was not merged with any other reaction. A
%                non-zero integer means the reaction was merged with all
%                other rxns sharing the same integer.
% origRxnsToZero A logical vector saying which of the original rxns should not
%                be part of the problem; the score for these reactions is set to 0.
%                Since 0 means "excluded", an original score of 0 and a group
%                score that sums to 0 while at least one score of the group
%                is not 0 are set to 0.01.


newRxnScores = zeros(length(model.rxns),1);
[~,ia,ib] = intersect(model.rxns,origRxnIds);
grpIdsMerged = nan(length(model.rxns),1);
grpIdsMerged(ia) = groupIds(ib);
%check if any of the original scores are 0, in that case change them to 0.01 (unlikely)
origRxnScores(origRxnScores == 0) = 0.01;
%Then set the rxn scores for rxns to zero to 0
origRxnScores(origRxnsToZero) = 0;

%fill in original scores
newRxnScores(ia) = origRxnScores(ib);

%Sum the scores per group. A sum of 0 from scores that are not all 0 becomes
%0.01, since 0 means "excluded"
inGroup = groupIds ~= 0;
sz = [max([groupIds(:);1]) 1];
groupScores = accumarray(reshape(groupIds(inGroup),[],1),reshape(origRxnScores(inGroup),[],1),sz);
anyScored = accumarray(reshape(groupIds(inGroup),[],1),reshape(double(origRxnScores(inGroup) ~= 0),[],1),sz) > 0;
groupScores(groupScores == 0 & anyScored) = 0.01;

merged = grpIdsMerged > 0;
newRxnScores(merged) = groupScores(grpIdsMerged(merged));

end
