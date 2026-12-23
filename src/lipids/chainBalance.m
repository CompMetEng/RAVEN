function [supply, demand] = chainBalance(config, condition)
% chainBalance  The chains that the chain abundances supply and that the class abundances need.
%
% The classes with chains in the biomass need abundance / mean species molar mass species per
% gDW, each with one chain per R group in the class formula (positions counts unoccupied positions
% too). The chain abundances (g/gDW) divided by the molar mass of the chain supply them. The two
% agree when both come from one lipidomics dataset; the SLIME model needs them to agree within a
% few tenths of a percent to grow. slimer warns when they differ by more than 0.5 %.
% balanceChainAbundance scales the chain abundances to the demand.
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
% supply : double
%     chains supplied by the chain abundances, in mmol/gDW.
% demand : double
%     chains needed by the class abundances, in mmol/gDW.
%
% See also
% --------
% balanceChainAbundance, chainFractions, setLipidComposition, slimer

fraction = chainFractions(config, condition);
labels = {config.chains.label};
supply = 0;
for i = 1:numel(config.chains)
    value = abundanceValue(config.chainAbundance, config.chains(i).label, condition);
    supply = supply + value / (formulaMass(formulaCounts(config.chains(i).formula)) / 1000);
end
demand = 0;
for i = 1:numel(config.classes)
    cls = config.classes(i);
    if isempty(cls.biomassMet) || cls.positions == 0
        continue;
    end
    value = abundanceValue(config.classAbundance, cls.name, condition);
    if isnan(value)
        continue;
    end
    counts = formulaCounts(cls.formula);
    if ~isfield(counts, 'R')
        continue;
    end
    mw = meanSpeciesMass(counts, labels, fraction);
    demand = demand + value / (mw / 1000) * counts.R;
end
end
