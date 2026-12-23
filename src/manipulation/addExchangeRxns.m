function [model, addedRxns]=addExchangeRxns(model,reactionType,varargin)
% addExchangeRxns  Add exchange reactions for some metabolites.
%
% The function builds the stoichiometric columns directly from the metabolite list,
% without the equation parsing of addRxns, which makes it faster for adding exchange
% reactions. New reactions are
% named "metName exchange (TYPE)" and have the ids "EXC_TYPE_METID", where TYPE is IN,
% OUT or BOTH according to reactionType. An id that is already in the model gets a
% numbered suffix.
%
% Parameters
% ----------
% model : struct
%     a model structure.
% reactionType : char
%     the type of reactions to add:
%
%     - 'in'   : input reactions
%     - 'out'  : output reactions
%     - 'both' : reversible input and output reactions. The positive direction
%       corresponds to output
%
% Name-Value Arguments
% --------------------
% mets : cell or logical or double
%     a cell array of metabolite ids, a logical vector with one element per metabolite of
%     the model, or a vector of metabolite indexes to add reactions for
%     (default model.mets). An empty cell array or mask selects none.
%
% Returns
% -------
% model : struct
%     updated model structure.
% addedRxns : cell
%     ids of the added reactions.
%
% Examples
% --------
%     [model, addedRxns] = addExchangeRxns(model, reactionType, mets);

p=parseRAVENargs(varargin, {'mets',[]});
mets=p.mets;
if isequal(mets,[])
    mets=model.mets;
elseif ~islogical(mets) && ~isnumeric(mets)
    mets=convertCharArray(mets);
end
J=getIndexes(model,mets,'mets',false);
nRxns=numel(J);
nOldRxns=numel(model.rxns);

reactionType=char(upper(reactionType));
if ~any(strcmp(reactionType,{'IN','OUT','BOTH'}))
    error('RAVEN:badInput','reactionType must be "in", "out" or "both".');
end
if nRxns==0
    addedRxns=cell(0,1);
    return
end
isBoth=strcmp(reactionType,'BOTH');

rxnsToAdd.rxns=matlab.lang.makeUniqueStrings(strcat('EXC_',reactionType,'_',model.mets(J)),model.rxns);
rxnsToAdd.rxnNames=strcat(model.metNames(J),' exchange (',reactionType,')');
rxnsToAdd.lb=zeros(nRxns,1);
if isBoth
    rxnsToAdd.lb(:)=-1000;
end
rxnsToAdd.ub=ones(nRxns,1)*1000;
rxnsToAdd.rev=repmat(double(isBoth),nRxns,1);
addedRxns=rxnsToAdd.rxns;

model=appendEntries(model,'rxn',rxnsToAdd);
%Production is positive for OUT and BOTH
coefficient=-1;
if strcmp(reactionType,'IN')
    coefficient=1;
end
model.S=[model.S(:,1:nOldRxns) sparse(J,(1:nRxns)',coefficient,numel(model.mets),nRxns)];
if isfield(model,'equations')
    newRxns=nOldRxns+1:nOldRxns+nRxns;
    model.equations(newRxns)=constructEquations(model,newRxns);
end
if isfield(model,'rxnComps')
    fprintf('NOTE: The exchange reactions are assigned to the first compartment\n');
end
end
