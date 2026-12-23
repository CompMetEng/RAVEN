function out = runSimpleOptKnock(model, targetRxn, biomassRxn, varargin)
% runSimpleOptKnock  Find deletions that couple metabolite production to growth.
%
% Checks all gene or reaction deletions for growth-coupled metabolite
% production, by testing combinations of up to maxNumKO deletions. The
% production rate of a combination is the minimal production rate at maximal
% growth, which is the rate that growth guarantees. A combination is
% reported if the growth rate exceeds minGrowth and the product of growth
% rate and production rate exceeds the value of each of its subsets
% (including the wild type) by more than 1 %. Combinations with a subset
% whose growth rate does not exceed minGrowth are not tested. The method is
% not defined as a MILP and is therefore slow.
%
% Parameters
% ----------
% model : struct
%     a model structure.
% targetRxn : char
%     identifier of target reaction.
% biomassRxn : char
%     identifier of biomass reaction.
%
% Name-Value Arguments
% --------------------
% deletions : cell
%     cell array with gene or reaction identifiers that should be
%     considered for knockout (default model.rxns, or model.genes if
%     genesOrRxns is 'genes').
% genesOrRxns : char
%     string indicating whether deletions parameter is given with 'genes'
%     or 'rxns' identifiers (default 'rxns').
% maxNumKO : double
%     maximum number of simultaneous knockouts (default 1).
% minGrowth : double
%     minimum growth rate in 1/h (default 0.05). For a model that grows slower
%     than about 0.1 1/h, give a fraction of its maximum growth rate.
%
% Returns
% -------
% out : struct
%     structure with deletion strategies that result in growth-coupled
%     production, with fields:
%
%     - KO : cell array with gene(s) or reaction(s) to be deleted, one row
%       per strategy and maxNumKO columns. The first columns are empty for
%       strategies with fewer deletions.
%     - growthRate : vector with growth rates after deletion.
%     - prodRate : vector with the guaranteed production rates after
%       deletion.
%     - score : vector with the product of growth rate and production rate.
%
% Examples
% --------
%     out = runSimpleOptKnock(model, targetRxn, biomassRxn, deletions, ...
%         genesOrRxns, maxNumKO, minGrowth);

p=parseRAVENargs(varargin, {'deletions',[]; 'genesOrRxns','rxns'; 'maxNumKO',1; 'minGrowth',0.05});
deletions=p.deletions;
genesOrRxns=char(p.genesOrRxns);
maxNumKO=p.maxNumKO;
minGrowth=p.minGrowth;
if ~any(strcmp(genesOrRxns,{'genes','rxns'}))
    error('RAVEN:badInput','genesOrRxns should be ''genes'' or ''rxns''.');
end
if isempty(deletions)
    deletions = model.(genesOrRxns);
else
    deletions = convertCharArray(deletions);
end
deletionIdx = getIndexes(model,deletions,genesOrRxns);
if strcmp(genesOrRxns,'genes')
    ruleTrees = cellfun(@parseGrRule,model.grRules,'UniformOutput',false);
end

out.KO         = cell(0,maxNumKO); % The KO genes/rxns
out.growthRate = zeros(0,1);
out.prodRate   = zeros(0,1);
out.score      = zeros(0,1);

biomassIdx = getIndexes(model,biomassRxn,'rxns');
targetIdx  = getIndexes(model,targetRxn,'rxns');
model = setParam(model,'obj',biomassIdx,1);
[solWT, hsSol] = solveLP(model);
if isempty(solWT.f)
    error('RAVEN:badInput','The model has no solution without deletions: %s.',solWT.msg);
end

% The sets of the previous round: the indexes in deletions, the solution, and
% the highest score of the set and its subsets
nDeletions = numel(deletions);
sets   = zeros(1,0);
fluxes = solWT.x;
growth = solWT.f;
best   = solWT.f*guaranteedRate(model,solWT.f,solWT.x(targetIdx));

for k = 1:maxNumKO
    index = containers.Map('KeyType','char','ValueType','double');
    for i = 1:size(sets,1)
        index(sprintf('%d,',sets(i,:))) = i;
    end
    newSets   = zeros(0,k);
    newFluxes = zeros(numel(model.rxns),0);
    newGrowth = zeros(0,1);
    newBest   = zeros(0,1);
    lastIndex = max([sets zeros(size(sets,1),1)],[],2);
    PB = progressReport(sum(nDeletions-lastIndex),sprintf('Running simple OptKnock, %d deletion(s)',k));
    for i = 1:size(sets,1)
        % Every combination is formed once, with increasing indexes
        for j = lastIndex(i)+1:nDeletions
            count(PB);
            set = [sets(i,:) j];
            bestOfSubsets = best(i);
            allViable = true;
            for s = 1:k-1
                key = sprintf('%d,',set([1:s-1 s+1:k]));
                allViable = allViable && isKey(index,key);
                if ~allViable
                    break
                end
                bestOfSubsets = max(bestOfSubsets,best(index(key)));
            end
            if ~allViable
                continue
            end

            closed = closedRxns(set);
            modelKO = model;
            modelKO.lb(closed) = 0;
            modelKO.ub(closed) = 0;
            if any(fluxes(closed,i)~=0)
                solKO = solveLP(modelKO,0,[],hsSol);
                if isempty(solKO.f)
                    continue
                end
                growthRate = solKO.f;
                x = solKO.x;
            else
                % The solution of the subset is also optimal for this set
                growthRate = growth(i);
                x = fluxes(:,i);
            end
            if growthRate <= minGrowth
                continue
            end

            % The rate in one optimal solution is an upper limit of the
            % guaranteed rate, which then only matters if this is high enough
            prodRate = x(targetIdx);
            if growthRate*prodRate > bestOfSubsets*1.01
                prodRate = guaranteedRate(modelKO,growthRate,prodRate);
                if growthRate*prodRate > bestOfSubsets*1.01
                    out.KO(end+1,maxNumKO-k+1:maxNumKO) = reshape(deletions(set),1,[]);
                    out.growthRate(end+1,1) = growthRate;
                    out.prodRate(end+1,1)   = prodRate;
                    out.score(end+1,1)      = growthRate*prodRate;
                    bestOfSubsets = growthRate*prodRate;
                end
            end
            if k < maxNumKO
                newSets(end+1,:)   = set; %#ok<AGROW>
                newFluxes(:,end+1) = x; %#ok<AGROW>
                newGrowth(end+1,1) = growthRate; %#ok<AGROW>
                newBest(end+1,1)   = bestOfSubsets; %#ok<AGROW>
            end
        end
    end
    PB.done;
    sets = newSets;
    fluxes = newFluxes;
    growth = newGrowth;
    best = newBest;
end

    function closed = closedRxns(set)
        if strcmp(genesOrRxns,'rxns')
            closed = deletionIdx(set);
        else
            closed = closedRxnsWithoutGenes(model,ruleTrees,deletionIdx(set));
        end
    end

    function rate = guaranteedRate(modelKO,growthRate,rate)
        % Minimal production rate at maximal growth. rate is the production
        % rate in one solution with maximal growth
        if rate > 1e-10
            modelKO.lb(biomassIdx) = growthRate*(1-1e-6);
            modelKO.c(:) = 0;
            modelKO.c(targetIdx) = -1;
            sol = solveLP(modelKO);
            if isinf(sol.f)
                rate = 0;
            elseif ~isempty(sol.f)
                rate = sol.x(targetIdx);
            end
        end
        rate(rate<1e-10) = 0; % Filter out results from solver tolerance
    end
end
