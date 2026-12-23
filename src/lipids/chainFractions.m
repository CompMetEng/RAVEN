function fraction = chainFractions(config, condition)
% chainFractions  Molar fraction of each chain, from the chain abundances (g/gDW) of a condition.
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
% fraction : double
%     column vector with one fraction per element of config.chains, summing to 1.
%
% See also
% --------
% setLipidComposition

molar = zeros(numel(config.chains), 1);
for i = 1:numel(config.chains)
    value = abundanceValue(config.chainAbundance, config.chains(i).label, condition);
    if isnan(value)
        error('chainFractions:missingAbundance', 'no abundance of chain ''%s'' for condition ''%s''', ...
            config.chains(i).label, condition);
    end
    molar(i) = value / (formulaMass(formulaCounts(config.chains(i).formula)) / 1000);
end
fraction = molar / sum(molar);
end
