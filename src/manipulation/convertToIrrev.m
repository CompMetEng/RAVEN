function [irrevModel,matchRev,rev2irrev,irrev2rev]=convertToIrrev(model,varargin)
% convertToIrrev  Convert a model to irreversible form.
%
% Reversible reactions are split into one forward and one reverse
% reaction. A reaction is reversible if model.rev is set or if its lower
% bound is negative. The reverse reactions are named 'rxnID_REV', and their
% objective coefficients have the opposite sign. A warning is shown if the
% model already has a reaction with such an id.
%
% Parameters
% ----------
% model : struct
%     a model structure.
%
% Name-Value Arguments
% --------------------
% rxns : cell
%     cell array with the ids of the reactions to split, if reversible (default
%     model.rxns). An empty cell array selects none.
%
% Returns
% -------
% irrevModel : struct
%     a model structure where reversible reactions have been split into
%     one forward and one reverse reaction.
% matchRev : double
%     index of the reverse copy for each reaction that was split, and 0 for all
%     other reactions of irrevModel.
% rev2irrev : cell
%     forward and backward reactions for reversible reactions.
% irrev2rev : double
%     matching all reactions back to original model.
%
% Examples
% --------
%     [irrevModel,matchRev,rev2irrev,irrev2rev]=convertToIrrev(model,rxns);

p=parseRAVENargs(varargin, {'rxns',[]});
rxns=p.rxns;
if isequal(rxns,[])
    I=true(numel(model.rxns),1);
else
    rxns=convertCharArray(rxns);
    I=getIndexes(model,rxns,'rxns',true);
end

irrevModel=model;
%GECKO supplies rev as logical, and checkModelStruct requires a number
irrevModel.rev=double(irrevModel.rev);

%A reaction that can run backwards is split also if model.rev says that it is
%irreversible, since the bounds decide what a solver does with it
revIndexesBool=(model.rev(:)~=0 | model.lb(:)<0) & I;
revIndexes=find(revIndexesBool);
numOrigRxns=numel(model.rxns);
numRevRxns=numel(revIndexes);

if numRevRxns>0
    irrevModel=extendModelFields(irrevModel,'rxn',revIndexes);
    newRxns=numOrigRxns+(1:numRevRxns)';
    irrevModel.S(:,newRxns)=-irrevModel.S(:,newRxns);
    irrevModel.rev([revIndexes;newRxns])=0;
    
    %The forward copy takes the positive part of the flux range and the
    %reverse copy the negative part
    irrevModel.lb(revIndexes)=max(model.lb(revIndexes),0);
    irrevModel.ub(revIndexes)=max(model.ub(revIndexes),0);
    irrevModel.lb(newRxns)=max(-model.ub(revIndexes),0);
    irrevModel.ub(newRxns)=max(-model.lb(revIndexes),0);
    
    %Opposite objective coefficients, so that the objective is that of the net
    %flux. With a zero for the reverse copy, the two copies could cycle and
    %the optimum would be the bound of the forward copy
    irrevModel.c(newRxns)=-model.c(revIndexes);
    
    irrevModel.rxns(newRxns)=strcat(model.rxns(revIndexes),'_REV');
    duplicated=ismember(irrevModel.rxns(newRxns),model.rxns);
    if any(duplicated)
        warning('RAVEN:warning','%s',ravenList('The model already has reactions with the ids of these reverse reactions:',irrevModel.rxns(newRxns(duplicated))));
    end
    if isfield(model,'rxnNames')
        irrevModel.rxnNames(newRxns)=strcat(model.rxnNames(revIndexes),{' (reversible)'});
    end
    if isfield(model,'rxnDeltaG')
        irrevModel.rxnDeltaG(newRxns)=-model.rxnDeltaG(revIndexes); % Invert dG for reversed rxns
    end
    if isfield(model,'equations')
        irrevModel.equations(newRxns)=constructEquations(irrevModel,newRxns);
    end
end
    % Additional output
    if nargout>1
        irrev2rev = [transpose(1:numOrigRxns);revIndexes];
        rev2irrev = num2cell(transpose(1:numOrigRxns));
        % The reverse copy of original reaction revIndexes(i) is appended
        % after all numOrigRxns forward copies, at position i within that
        % block -- so its irrevModel index is numOrigRxns+i, matching how
        % matchRev computes the same thing below. A bare 1:numRevRxns
        % here (i.e. without the +numOrigRxns offset) named the reaction's
        % rank among reversible reactions instead of its actual position.
        newIdxs   = [revIndexes transpose(1:numRevRxns)+numOrigRxns];
        for i=1:numRevRxns
            rev2irrev{revIndexes(i)} = newIdxs(i,:);
        end
        matchRev  = zeros(numel(irrev2rev),1);
        matchRev(revIndexes) = (1:numRevRxns)+numOrigRxns;
    end
end
