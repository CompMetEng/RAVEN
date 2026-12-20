function [config, factor] = balanceChainAbundance(config, condition)
% balanceChainAbundance  Scale the chain abundances of a condition to the chains the classes need.
%
% All chains are scaled by the same factor, so the chain distribution stays as measured and only
% the total changes. Use it when chainBalance shows that the chains supplied and needed disagree,
% for example because the class and chain abundances were measured or scaled separately; the SLIME
% model can only grow when the two agree within a few tenths of a percent.
%
% Parameters
% ----------
% config : struct
%     lipid config from readLipidConfig.
% condition : char
%     condition column of the abundance tables.
%
% Returns
% -------
% config : struct
%     the config with the scaled chain abundances of the condition.
% factor : double
%     the factor that the chain abundances were multiplied with.
%
% Examples
% --------
%     config = balanceChainAbundance(config, 'O400');
%     slimerModel = slimer(pooledModel, config, 'O400');
%
% See also
% --------
% chainBalance, slimer

[supply, demand] = chainBalance(config, condition);
if supply <= 0 || demand <= 0
    error('balanceChainAbundance:nothingToBalance', 'no chains to balance for condition ''%s''', condition);
end
factor = demand / supply;
pick = strcmp({config.chainAbundance.condition}, condition);
for i = find(pick)
    config.chainAbundance(i).value = factor * config.chainAbundance(i).value;
end
end
