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
