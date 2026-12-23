function balanceStructure=getElementalBalance(model,varargin)
% getElementalBalance  Check whether the reactions of a model are balanced.
%
% Checks whether the reactions are elementally balanced, using the
% metFormulas field or, when that is absent, the inchis field. An error is
% thrown if the model has neither field. The charge balance is reported
% separately.
%
% Parameters
% ----------
% model : struct
%     a model structure.
%
% Name-Value Arguments
% --------------------
% rxns : cell or logical or double
%     either a cell array of reaction IDs, a logical vector with the same
%     number of elements as reactions in the model, or a vector of
%     indexes. Only these reactions are checked (default model.rxns).
%     An empty cell array or mask selects none.
% printUnbalanced : logical
%     print warnings about the reactions that are unbalanced
%     (default false).
% printUnparsable : logical
%     print warnings about the reactions that cannot be balanced because of
%     missing information or parsing errors (default false).
%
% Returns
% -------
% balanceStructure : struct
%     elemental balance structure with fields:
%
%     - balanceStatus : 1 if the reaction is balanced, 0 if it is
%       unbalanced, -1 if it could not be balanced due to missing
%       information (including a reaction without metabolites), -2 if it
%       could not be balanced because a formula could not be parsed.
%       Elemental only; charge is reported in chargeStatus
%     - chargeStatus : 1 if the reaction is charge balanced, 0 if it is
%       not, -1 if any participating metabolite has no charge, the reaction
%       has no metabolites, or the model has no metCharges field; the
%       charge balance is then unknown
%     - chargeResidual : the sum of charges over the reaction, NaN where
%       chargeStatus is -1
%     - elements : struct with fields abbrevs (cell array with
%       abbreviations for all used elements) and names (cell array with
%       the names for all used elements)
%     - leftComp : MxN matrix with the sum of coefficients for each of the
%       elements (N) for the left side of the reactions (M)
%     - rightComp : the corresponding matrix for the right side
%
% Examples
% --------
%     balanceStructure = getElementalBalance(model, rxns, printUnbalanced, printUnparsable);

p=parseRAVENargs(varargin, {'rxns',[]; 'printUnbalanced',false; 'printUnparsable',false});
rxns=p.rxns;
selectsAll=isequal(rxns,[]); %an empty cell array or mask selects none
if ~selectsAll && ~islogical(rxns) && ~isnumeric(rxns)
    rxns=convertCharArray(rxns);
end
printUnbalanced=p.printUnbalanced;
printUnparsable=p.printUnparsable;

if ~selectsAll
    %rxnOrder maps the reactions of the reduced model to those requested
    [keptRxns,~,rxnOrder]=unique(getIndexes(model,rxns,'rxns'));
    toRemove=true(numel(model.rxns),1);
    toRemove(keptRxns)=false;
    model=removeReactions(model,toRemove,true);
end

balanceStructure.balanceStatus=nan(numel(model.rxns),1);

%Get the formulas
if isfield(model,'metFormulas')
    [balanceStructure.elements, useMat, exitFlag]=parseFormulas(model.metFormulas, true);
else
    if isfield(model,'inchis')
        [balanceStructure.elements, useMat, exitFlag]=parseFormulas(model.inchis, true,true);
    else
        EM='The model must contain either the "metFormulas" or the "inchis" field in order to test for elemental balancing';
        error('RAVEN:badInput', '%s', EM);
    end
end

%Look at the right and left side of the reactions separately
S{1}=model.S;
S{2}=model.S;
S{1}(S{1}>0)=0; %Left side
S{2}(S{2}<0)=0; %Right side
S{1}=abs(S{1}); %Both should have positive values

%A formula that could not be parsed (-2) is a more serious error than a missing
%formula (-1)
involved=double(model.S~=0)';
balanceStructure.balanceStatus(involved*double(exitFlag==0)>0)=-1;
balanceStructure.balanceStatus(involved*double(exitFlag==-1)>0)=-2;

%Elemental composition per reaction
balanceStructure.leftComp=full(S{1}'*useMat);
balanceStructure.rightComp=full(S{2}'*useMat);

%Now compare the left and right sides to find which are unbalanced. This is
%done even if the reaction as a whole could not be balanced
total=abs(balanceStructure.rightComp-balanceStructure.leftComp)>10^-8; %To deal with roundoff error

%Get which reactions are unbalanced. Do not change an error to just
%unbalanced
balanceStructure.balanceStatus(any(total,2))=min(balanceStructure.balanceStatus(any(total,2)),0);

%Reactions with no metabolites are not balanced
emptyRxns = full(sum(model.S ~= 0, 1).' == 0);
balanceStructure.balanceStatus(emptyRxns) = min(-1, balanceStructure.balanceStatus(emptyRxns));

%The remaining ones are all balanced
balanceStructure.balanceStatus(isnan(balanceStructure.balanceStatus))=1;

%Charge balance. This is reported separately from balanceStatus, which
%callers such as removeBadRxns and printModelStats read as a purely
%elemental verdict.
balanceStructure.chargeStatus=zeros(numel(model.rxns),1);
balanceStructure.chargeResidual=nan(numel(model.rxns),1);
if ~isfield(model,'metCharges')
    balanceStructure.chargeStatus(:)=-1;
else
    %The charges that are not known are left out of the sum, and the reactions
    %with such a metabolite are then marked as unknown
    charges=double(model.metCharges(:));
    isUnknown=isnan(charges);
    charges(isUnknown)=0;
    residual=full(model.S'*charges);
    hasUnknown=emptyRxns | involved*double(isUnknown)>0;
    balanceStructure.chargeStatus(abs(residual)<=10^-8)=1; %Roundoff error
    balanceStructure.chargeStatus(hasUnknown)=-1;
    balanceStructure.chargeResidual(~hasUnknown)=residual(~hasUnknown);
end

%Print warnings
toPrint=[];
if printUnbalanced==true
    toPrint=[toPrint;find(balanceStructure.balanceStatus==0)];
end
if printUnparsable==true
    toPrint=[toPrint;find(balanceStructure.balanceStatus<0)];
end

toPrint=sort(toPrint);
for i=1:numel(toPrint)
    if balanceStructure.balanceStatus(toPrint(i))<0
        if balanceStructure.balanceStatus(toPrint(i))==-1
            EM=['The reaction ' model.rxns{toPrint(i)} ' could not be balanced due to missing information'];
            warning('RAVEN:warning', '%s', EM);
        else
            EM=['The reaction ' model.rxns{toPrint(i)} ' could not be balanced due to a parsing error'];
            warning('RAVEN:warning', '%s', EM);
        end
    else
        %Find the compounds that are not balanced
        notBalanced=find(total(toPrint(i),:));
        for j=1:numel(notBalanced)
            EM=['The reaction ' model.rxns{toPrint(i)} ' is not balanced with respect to ' balanceStructure.elements.names{notBalanced(j)}];
            warning('RAVEN:warning', '%s', EM);
        end
    end
end

% Give the entries in the order of the input reactions
if ~selectsAll
    for field={'balanceStatus','chargeStatus','chargeResidual','leftComp','rightComp'}
        balanceStructure.(field{1})=balanceStructure.(field{1})(rxnOrder,:);
    end
end
end
