function [notProduced, notProducedNames, neededForProductionMat,minToConnect,model]=checkProduction(model,varargin)
% checkProduction  Check which metabolites can be produced from a model.
%
% Checks which metabolites can be produced from a model under the current
% constraints.
%
% The function identifies which metabolites must be connected in order to
% have a fully connected network. It first identifies which metabolites
% can have a net production in the network. It then calculates which other
% metabolites must be able to have net production in order to have
% production of all metabolites in the network. If a network contains the
% equations A[external]->B, C->D, and D->E, production of C connects the
% metabolites D and E.
%
% Parameters
% ----------
% model : struct
%     a model structure.
%
% Name-Value Arguments
% --------------------
% checkNeededForProduction : logical
%     true to calculate, for each metabolite that could not be produced,
%     which of the other such metabolites can be produced when an uptake
%     reaction for it is added (default false).
% excretionFromCompartments : cell
%     cell array with compartment ids from which metabolites can be excreted
%     (default model.comps).
% printDetails : logical
%     true to print the metabolites that could not be produced to the command
%     window (default true).
%
% Returns
% -------
% notProduced : double
%     indices of metabolites that could not be produced, counted among the
%     metabolites in the compartments of excretionFromCompartments, in model
%     order.
% notProducedNames : cell
%     cell array with names and compartments for metabolites that could not
%     be produced.
% neededForProductionMat : logical
%     matrix where n x m is true if metabolite n allows for production of
%     metabolite m, which includes metabolite n itself. The rows and
%     columns follow the order of notProduced. It is empty if
%     checkNeededForProduction is false.
% minToConnect : cell
%     metabolites that need to be connected in order to be able to produce
%     all other metabolites, each with the number of metabolites it
%     connects. The metabolites are selected iteratively, each time the one
%     that connects the most remaining metabolites, so the number of
%     metabolites need not be the global minimum. It is empty if
%     checkNeededForProduction is false.
% model : struct
%     model structure with an excretion reaction added for each metabolite
%     in the compartments of excretionFromCompartments. All added reactions
%     are excretion reactions, also when checkNeededForProduction is true.
%
% Examples
% --------
%     [notProduced, notProducedNames, neededForProductionMat, minToConnect, model] = ...
%         checkProduction(model, checkNeededForProduction, excretionFromCompartments, printDetails);

p=parseRAVENargs(varargin, {'checkNeededForProduction',false; ...
    'excretionFromCompartments',[]; ...
    'printDetails',true});
checkNeededForProduction=p.checkNeededForProduction;
excretionFromCompartments=p.excretionFromCompartments;
printDetails=p.printDetails;

if isempty(excretionFromCompartments)
    excretionFromCompartments=model.comps;
else
    excretionFromCompartments=convertCharArray(excretionFromCompartments);
end

%Add an exchange reaction for each metabolite in the allowed compartments
%and see if it can carry a flux
allowedMetIds=ismember(model.comps(model.metComps),excretionFromCompartments);
allowedMetIndexes=find(allowedMetIds);
[model, addedRxns]=addExchangeRxns(model,'out',allowedMetIndexes);

canProduce=haveFlux(model,10^-5,addedRxns);

notProduced=find(~canProduce);
minToConnect={};
if checkNeededForProduction==true
    %For each of the metabolites that couldn't be produced allow uptake, as a
    %negative flux through its excretion reaction, and check which of the
    %other metabolites that couldn't be produced that can be produced
    neededForProductionMat=false(numel(notProduced));
    excretionRxns=numel(model.rxns)-numel(addedRxns)+notProduced;
    testModel=model;
    testModel.lb(testModel.lb==-inf)=-10000; %the bounds that haveFlux uses
    testModel.ub(testModel.ub==inf)=10000;
    hsSol=[];
    for i=1:numel(notProduced)
        uptakeModel=testModel;
        uptakeModel.lb(excretionRxns(i))=-1000;
        uptakeModel.ub(excretionRxns(i))=0;
        others=[1:i-1 i+1:numel(notProduced)];
        [canExcrete,hsSol]=findExcretable(uptakeModel,excretionRxns(others),hsSol);
        neededForProductionMat(i,others(canExcrete))=true;
        neededForProductionMat(i,i)=true;
    end
    %Calculate the smallest number of metabolites that must be connected to
    %make everything connected and return their names
    
    %The algorithm is relatively straight forward. It finds the metabolite
    %that connects the most unconnected metabolites (iteratively), adds it
    %and removes the now connected metabolites until all are connected.
    %This is not guaranteed to find the global minimum
    neededForProdTemp=neededForProductionMat;
    while 1==1
        %Get all metabolites a metabolite makes connected
        totalConnected=false(size(neededForProdTemp));
        for i=1:numel(notProduced)
            totalConnected(i,:)=neededForProdTemp(i,:);
            
            lastIter=0;
            while 1==1
                [~, a]=find(neededForProdTemp(totalConnected(i,:),:));
                totalConnected(i,a)=true;
                if numel(a)==lastIter
                    break; %No more connections were possible
                else
                    lastIter=numel(a);
                end
            end
        end
        [connections, mostConnected]=max(sum(totalConnected,2));
        
        if connections>0
            %Add the most connected metabolite to the list and remove all
            %metabolites that it's connected to
            metID=allowedMetIndexes(notProduced(mostConnected));
            entry=[model.metNames{metID},'[',model.comps{model.metComps(metID)},'] (connects ' num2str(connections) ' metabolites)'];
            minToConnect=[minToConnect;entry];
            neededForProdTemp(totalConnected(mostConnected,:),:)=false;
            neededForProdTemp(:,totalConnected(mostConnected,:))=false;
        else
            break;
        end
    end
else
    neededForProductionMat=[];
end

notProducedNames=strcat(model.metNames(allowedMetIndexes(notProduced)),'[',model.comps(model.metComps(allowedMetIndexes(notProduced))),']');

if printDetails==true
    fprintf('The following metabolites could not be produced:\n');
    [notProducedNamesTemp,perm]=sort(notProducedNames);
    
    if checkNeededForProduction==true
        neededForProdTemp=neededForProductionMat(:,perm);
        neededForProdTemp=neededForProdTemp(perm,:);
        fprintf('\tIf the production of a metabolite is dependent on some other metabolites then those are printed under the name\n\n');
    end
    for i=1:numel(notProducedNamesTemp)
        fprintf('%s\n',notProducedNamesTemp{i});
        neededForProdTemp(i,i)=false; %Not neat to do this here. Prevent printing itself
        if checkNeededForProduction==true
            enablesProduction=find(neededForProdTemp(:,i));
            if any(enablesProduction)
                for j=1:numel(enablesProduction)
                    fprintf('\t%s\n',notProducedNamesTemp{enablesProduction(j)});
                end
            end
        end
    end
end
end

function [canCarry,hsSol]=findExcretable(model,rxns,hsSol)
%Find which of the reactions rxns can carry a positive flux above the cutoff. The
%sum of the undecided ones is maximised, and those with flux are decided, until
%the sum is too small for any of them. This takes a few LPs instead of one or two
%per reaction
cutOff=10^-5;
canCarry=false(numel(rxns),1);
while ~all(canCarry)
    rest=rxns(~canCarry);
    model.c(:)=0;
    model.c(rest)=1;
    [sol,hsSol]=solveLP(model,0,[],hsSol);
    if isempty(sol.x)
        %A forced flux makes the model infeasible. haveFlux tests the
        %reactions without the forced dead ends
        canCarry=haveFlux(model,cutOff,model.rxns(rxns));
        return
    end
    hasFlux=sol.x(rest)>cutOff;
    if any(hasFlux)
        undecided=find(~canCarry);
        canCarry(undecided(hasFlux))=true;
    elseif sum(sol.x(rest))<=cutOff
        return
    else
        %The sum exceeds the cutoff only as a total: test one by one
        canCarry(~canCarry)=haveFlux(model,cutOff,model.rxns(rest));
        return
    end
end
end
