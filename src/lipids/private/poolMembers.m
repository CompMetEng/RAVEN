function [rows, chainIdx] = poolMembers(model, chains, pool)
% poolMembers  The chain-specific metabolites that a pooling reaction joins.
%
% They are read from the config and not from the reaction, in which a chain with abundance 0 has no
% coefficient.
%
% Parameters
% ----------
% model : struct
%     pooled RAVEN model.
% chains : struct
%     config.chains.
% pool : struct
%     element of config.pools.
%
% Returns
% -------
% rows : double
%     indices in model.mets, increasing.
% chainIdx : double
%     index in chains of each metabolite.

field = 'acylCoa';
if strcmp(pool.kind, 'fatty_acid')
    field = 'fattyAcid';
end
rows = zeros(0, 1);
chainIdx = zeros(0, 1);
for i = 1:numel(chains)
    k = find(ismember(model.mets, chains(i).(field)));
    k = k(strcmp(reshape(model.comps(model.metComps(k)), [], 1), pool.comp));
    rows = [rows; k(:)]; %#ok<AGROW>
    chainIdx = [chainIdx; repmat(i, numel(k), 1)]; %#ok<AGROW>
end
[rows, order] = sort(rows);
chainIdx = chainIdx(order);
end
