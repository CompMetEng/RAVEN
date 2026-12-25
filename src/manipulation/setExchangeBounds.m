function [exchModel,unusedMets] = setExchangeBounds(model,varargin)
% setExchangeBounds  Define exchange flux bounds for a set of metabolites.
%
% Parameters
% ----------
% model : struct
%     a model structure.
%
% Name-Value Arguments
% --------------------
% mets : cell or double
%     a cell array of metabolite names (case insensitive) or metabolite
%     IDs, or a vector of indices in model.mets (default all exchanged
%     metabolites). An empty cell array selects none, so that closeOthers
%     closes the import of all of them.
% lb : double
%     lower bound of exchange flux. Either a vector of bounds corresponding
%     to each of the provided metabolites, or a single value that is applied
%     to all (default model.annotation.defaultLB if it exists, otherwise
%     -1000). Without mets, only a single value is accepted.
% ub : double
%     upper bound of exchange flux. Either a vector of bounds corresponding
%     to each of the provided metabolites, or a single value that is applied
%     to all (default model.annotation.defaultUB if it exists, otherwise
%     1000). Without mets, only a single value is accepted.
% closeOthers : logical
%     close the exchange reactions of all exchanged metabolites that are not
%     in the provided list. This prevents import of these metabolites and
%     leaves their export unchanged. Import is negative flux through a
%     reaction that is written as "met =>" and positive flux through one
%     that is written as "=> met", so each reaction is closed by the sign of
%     its own stoichiometric coefficient (default true).
% mediaOnly : logical
%     only consider exchange reactions involving exchange to or from the
%     extracellular (media) compartment. Reactions such as "sink" reactions
%     that exchange metabolites directly with an intracellular compartment
%     are therefore ignored, although "getExchangeRxns" identifies such
%     reactions as exchange reactions. The extracellular compartment is the
%     one named "extracellular" in the "compNames" field (case insensitive).
%     The "compNames" and "metComps" fields are required; an error is thrown
%     if either is missing or if no compartment has this name
%     (default false).
%
% Returns
% -------
% exchModel : struct
%     a model structure with updated exchange flux bounds for the provided
%     set of metabolites.
% unusedMets : cell
%     metabolites in mets that were not used because they are not involved
%     in any of the considered exchange reactions in the model.
%
% Examples
% --------
%     exchModel = setExchangeBounds(model, mets, lb, ub, closeOthers, ...
%         mediaOnly);
%
% Notes
% -----
% Exchange reactions involving more than one metabolite are ignored.
% closeOthers also closes the import of intracellular metabolites, for
% example through sink reactions; mediaOnly leaves those reactions as they
% are. The exchange reaction of the metabolite "prot_pool" stays open in
% both cases: in an ecModel it sets the total amount of enzyme.


% handle input arguments
p=parseRAVENargs(varargin, {'mets',[]; 'lb',[]; 'ub',[]; 'closeOthers',true; 'mediaOnly',false});
mets=p.mets;
selectsNone=isempty(mets) && ~isequal(mets,[]);
if selectsNone
    mets=cell(0,1);
elseif ~islogical(mets) && ~isnumeric(mets)
    mets=convertCharArray(mets);
end

lb=p.lb;
if isempty(lb)
    if isfield(model,'annotation') && isfield(model.annotation,'defaultLB')
        lb = model.annotation.defaultLB;
    else
        lb = -1000;
    end
end

ub=p.ub;
if isempty(ub)
    if isfield(model,'annotation') && isfield(model.annotation,'defaultUB')
        ub = model.annotation.defaultUB;
    else
        ub = 1000;
    end
end

closeOthers=p.closeOthers;
if isempty(closeOthers)
    closeOthers = true;
end

mediaOnly=p.mediaOnly;
if mediaOnly
    if ~all(isfield(model,{'compNames','metComps'}))
        error('mediaOnly option requires the "compNames" and "metComps" model fields.');
    end
end


% for models with an "unconstrained" field, generate a version of the model
% where all the unconstrained metabolites have stoichiometric coeffs set to
% zero, but remain in the model to avoid index changes
model_temp = model;
if isfield(model,'unconstrained')
    model_temp.S(model_temp.unconstrained == 1,:) = 0;
end

% find exchange rxns, ignoring those involving more than one metabolite
[~,exchRxnInd] = getExchangeRxns(model);
exchRxnInd(sum(model_temp.S(:,exchRxnInd) ~= 0,1) > 1) = [];

% find all exchanged metabolites
exchMetInd = find(any(model_temp.S(:,exchRxnInd) ~= 0,2));

if ( mediaOnly )
    % ignore exchanged metabolites in non-extracellular compartments and
    % any exchange reactions involving these metabolites
    [~,extCompInd] = ismember('extracellular',lower(model.compNames));
    if extCompInd > 0
        ignoreMet = (model.metComps(exchMetInd) ~= extCompInd);
    else
        error('Could not find any compartments named "extracellular".');
    end
    ignoreRxn = any(model.S(exchMetInd(ignoreMet),exchRxnInd) ~= 0,1);
    exchMetInd(ignoreMet) = [];
    exchRxnInd(ignoreRxn) = [];
end

% prepare exchanged metabolites and bounds
if ~isequal(mets,[])
    
    % prepare lb and ub variables
    if numel(lb) == 1
        lb = lb*ones(size(mets));
    elseif numel(lb) ~= numel(mets)
        error('lb must be a single value or a vector of equal length as mets');
    end
    if numel(ub) == 1
        ub = ub*ones(size(mets));
    elseif numel(ub) ~= numel(mets)
        error('ub must be a single value or a vector of equal length as mets');
    end
    
    % map provided mets to exchanged metabolites
    if isnumeric(mets)
        % mets are provided as indices
        [isExch,metInd] = ismember(mets,exchMetInd);    
    elseif sum(ismember(lower(mets),lower(model.metNames))) > sum(ismember(mets,model.mets))
        % assume that mets are provided as names
        [isExch,metInd] = ismember(lower(mets),lower(model.metNames(exchMetInd)));
    else
        % assume that mets are provided as met IDs
        [isExch,metInd] = ismember(mets,model.mets(exchMetInd));
    end
    
    % get exchanged met indices and determine unused (non-exchanged) mets
    unusedMets = mets(~isExch);
    exchMetInd = exchMetInd(metInd(isExch));
    
    % update bound vectors
    lb = lb(isExch);
    ub = ub(isExch);
    
else
    % if no mets were provided, use all exchanged mets
    if numel(lb) > 1 || numel(ub) > 1
        error('Only one upper and one lower bound may be provide if metabolites are not specified.');
    else
        lb = lb*ones(size(exchMetInd));
        ub = ub*ones(size(exchMetInd));
    end
    unusedMets = {};
end

% check that at least one exchanged metabolite matches
if isempty(exchMetInd) && ~selectsNone
    fprintf('None of the provided metabolites were found in any exchange reactions.\n');
    exchModel = model;
    return
end

% determine which metabolite is exchanged in each exchange reaction
[metInd,rxnInd] = find(model_temp.S(exchMetInd,exchRxnInd) ~= 0);

% check for any metabolites that are exchanged in more than one reaction.
% metInd holds one entry per (metabolite,reaction) pair, so a metabolite
% involved in more than one exchange reaction is a value that occurs more
% than once in metInd. The occurrences are counted per unique value.
[uniqueMetInd,~,ic] = unique(metInd);
counts = accumarray(ic,1);
multiMetInd = exchMetInd(uniqueMetInd(counts>1));
if ~isempty(multiMetInd)
    fprintf('WARNING: The following metabolites are involved in more than one exchange reaction:\n');
    fprintf('\t%s\n',model.metNames{multiMetInd(1:min(numel(multiMetInd),10))});
    if numel(multiMetInd) > 10
        fprintf('\t... and %u more.\n',numel(multiMetInd)-10);
    end
end

% set exchange reaction bounds
% (both bounds at once: only the combination of the new values has to be valid)
model.lb(exchRxnInd(rxnInd)) = lb(metInd);
model.ub(exchRxnInd(rxnInd)) = ub(metInd);
invalidBound = exchRxnInd(rxnInd(model.lb(exchRxnInd(rxnInd)) > model.ub(exchRxnInd(rxnInd))));
if ~isempty(invalidBound)
    error('RAVEN:badInput','%s',ravenList('Invalid set of bounds for reaction(s):',model.rxns(invalidBound)));
end

if closeOthers
    % constrain import of all other exchange reactions to zero. A reaction
    % written as "met =>" has a coefficient below zero and imports with a
    % negative flux, so its bounds are raised to zero; one written as
    % "=> met" imports with a positive flux, so its bounds are lowered. The
    % protein pool of an ecModel is not an import from the medium, and the
    % model cannot carry flux through its enzymes without it.
    constrainInd = setdiff(exchRxnInd,exchRxnInd(rxnInd));
    isPool = any(model.S(strcmp(model.mets,'prot_pool'),constrainInd) ~= 0,1);
    constrainInd(isPool) = [];
    coeff = full(sum(model_temp.S(:,constrainInd),1))';
    forwardInd = constrainInd(coeff > 0);
    backwardInd = constrainInd(coeff <= 0);
    model.lb(backwardInd) = max(model.lb(backwardInd),0);
    model.ub(backwardInd) = max(model.ub(backwardInd),0);
    model.lb(forwardInd) = min(model.lb(forwardInd),0);
    model.ub(forwardInd) = min(model.ub(forwardInd),0);
end

% assign output model
exchModel = model;


