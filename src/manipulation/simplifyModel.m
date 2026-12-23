function [reducedModel, deletedReactions, deletedMetabolites]=simplifyModel(model,varargin)
% simplifyModel  Simplify a model by deleting reactions and metabolites.
%
% Deletes reactions and metabolites that cannot carry flux. The deleted
% reactions and metabolites identify different types of gaps.
%
% Parameters
% ----------
% model : struct
%     a model structure.
%
% Name-Value Arguments
% --------------------
% deleteUnconstrained : logical
%     delete metabolites marked as unconstrained in model.unconstrained, and
%     the compartments that are then left without metabolites (default true).
% deleteDuplicates : logical
%     delete all but the first occurrence of duplicate reactions, as found by
%     contractModel. Duplicate reactions have the same stoichiometry and
%     reversibility. The kept reaction takes the minimum lower bound, the
%     maximum upper bound and the maximum objective coefficient of the
%     duplicates, with a warning when these differ (default false).
% deleteZeroInterval : logical
%     delete reactions that are constrained to zero flux (default false).
% deleteInaccessible : logical
%     delete dead end reactions: reactions with a metabolite that the remaining
%     reactions only produce or only consume, in the directions that their
%     bounds allow, or that takes part in no other reaction (default false).
% deleteMinMax : logical
%     delete reactions that cannot carry a flux, as determined by haveFlux
%     after narrow bounds are widened, so that trace fluxes count. A reaction
%     that only a forced flux elsewhere prevents from carrying flux can be
%     kept. The run time grows with the number of
%     reactions, since haveFlux solves linear programs (default false).
% groupLinear : logical
%     group linearly dependent pathways. The grouped model is irreversible,
%     and all gene information (genes, rxnGeneMat, grRules and the
%     gene-associated fields) is deleted (default false).
% constrainReversible : logical
%     check if there are reversible reactions which can only carry flux in
%     one direction, and if so constrain them to be irreversible. A reversible
%     reaction that is constrained to one direction is not split into two
%     reactions when groupLinear converts the model to irreversible, so the
%     metabolites that it connects can meet the condition for grouping (one
%     producing and one consuming reaction) (default false).
% reservedRxns : cell
%     cell array with reaction IDs that are not deleted by
%     deleteZeroInterval, deleteInaccessible and deleteMinMax and not merged
%     by groupLinear (default none).
% suppressWarnings : logical
%     true if warnings should be suppressed (default false).
%
% Returns
% -------
% reducedModel : struct
%     an updated model structure.
% deletedReactions : cell
%     a cell array with the IDs of all deleted reactions, except those merged
%     into another reaction by groupLinear.
% deletedMetabolites : cell
%     a cell array with the IDs of all deleted metabolites, except those removed
%     by groupLinear.
%
% Examples
% --------
%     [reducedModel, deletedReactions, deletedMetabolites] = ...
%         simplifyModel(model, deleteUnconstrained, deleteDuplicates, ...
%         deleteZeroInterval, deleteInaccessible, deleteMinMax, ...
%         groupLinear, constrainReversible, reservedRxns, suppressWarnings);

p=parseRAVENargs(varargin, {'deleteUnconstrained',true; 'deleteDuplicates',false; 'deleteZeroInterval',false; 'deleteInaccessible',false; 'deleteMinMax',false; 'groupLinear',false; 'constrainReversible',false; 'reservedRxns',[]; 'suppressWarnings',false});
deleteUnconstrained=p.deleteUnconstrained;
deleteDuplicates=p.deleteDuplicates;
deleteZeroInterval=p.deleteZeroInterval;
deleteInaccessible=p.deleteInaccessible;
deleteMinMax=p.deleteMinMax;
groupLinear=p.groupLinear;
constrainReversible=p.constrainReversible;
reservedRxns=p.reservedRxns;
if ~isempty(reservedRxns)
    reservedRxns=convertCharArray(reservedRxns);
end
suppressWarnings=p.suppressWarnings;

reducedModel=model;
deletedReactions={};
deletedMetabolites={};

if deleteUnconstrained==true
    if isfield(reducedModel,'unconstrained')
        %Remove unbalanced metabolites
        deletedMetabolites=reducedModel.mets(reducedModel.unconstrained~=0);
        reducedModel=removeMets(reducedModel,reducedModel.unconstrained~=0,false,false,false,true);
        reducedModel=rmfield(reducedModel,'unconstrained');
    end
end

if deleteDuplicates==true
    %Merge duplicate reactions into the first occurrence and delete the
    %others. Reactions with the same stoichiometry and reversibility are
    %duplicates; the merged reaction keeps the widest bounds and the largest
    %objective coefficient (see contractModel)
    [reducedModel, rxnsToDelete, ~]=contractModel(reducedModel);
    deletedReactions=[deletedReactions; rxnsToDelete];
end

if deleteZeroInterval==true
    %Find all reactions where both LB and UB are 0
    zeroIntervalReactions=and(reducedModel.lb==0,reducedModel.ub==0);
    
    rxnsToDelete=setdiff(reducedModel.rxns(zeroIntervalReactions),reservedRxns);
    deletedReactions=[deletedReactions; rxnsToDelete];
    
    %Remove reactions
    reducedModel=removeReactions(reducedModel,rxnsToDelete);
    
    %Find metabolites that no longer are used and delete them
    notInUse=orphanedMets(reducedModel);
    deletedMetabolites=[deletedMetabolites;reducedModel.mets(notInUse)];
    
    %Remove metabolites
    reducedModel=removeMets(reducedModel,notInUse);
end

if deleteInaccessible==true
    %Print a warning if exchange metabolites have not been deleted yet. This
    %often means that the only allowed products are the metabolites that
    %are taken up be the system
    if isfield(reducedModel,'unconstrained') && suppressWarnings==false
        EM='Removing dead-end reactions before removing exchange metabolites';
        warning('RAVEN:warning', '%s', EM);
    end
    
    %The search works on masks, and the reactions and metabolites are removed
    %at the end. A reaction that only runs backwards does not count in its
    %forward direction. A blocked reaction counts as if it were open
    %forwards; deleteZeroInterval removes those
    keepRxns=true(numel(reducedModel.rxns),1);
    keepMets=true(numel(reducedModel.mets),1);
    isReserved=false(numel(reducedModel.rxns),1);
    if ~isempty(reservedRxns)
        isReserved(ismember(reducedModel.rxns,reservedRxns))=true;
    end
    backward=reducedModel.lb(:)<0;
    forward=~(backward & reducedModel.ub(:)<=0);
    produced=double(reducedModel.S>0);
    consumed=double(reducedModel.S<0);
    involved=produced+consumed;
    %A non-zero model.b is an exchange of the metabolite
    in=any(reducedModel.b<0,2);
    out=any(reducedModel.b>0,2);
    
    while true
        %Find all metabolites that are only reactants or only products, or that
        %participate in only one reaction. Delete those metabolites and
        %reactions. This is done until no more such reactions are found
        fwd=double(keepRxns & forward);
        bwd=double(keepRxns & backward);
        nProducing=produced*fwd+consumed*bwd+in;
        nConsuming=consumed*fwd+produced*bwd+out;
        nReactions=involved*double(keepRxns);
        notInUse=keepMets & (nProducing==0 | nConsuming==0 | (nReactions<=1 & ~in & ~out));
        
        rxnsNotInUse=keepRxns & ~isReserved & involved'*double(notInUse)>0;
        keepRxns(rxnsNotInUse)=false;
        deletedReactions=[deletedReactions; sort(reducedModel.rxns(rxnsNotInUse))];
        
        %Metabolites of a reserved reaction stay in the model
        orphaned=keepMets & involved*double(keepRxns)==0 & ~in & ~out;
        keepMets(orphaned)=false;
        deletedMetabolites=[deletedMetabolites; reducedModel.mets(orphaned)];
        
        if ~any(rxnsNotInUse)
            break;
        end
    end
    reducedModel=removeReactions(reducedModel,~keepRxns);
    reducedModel=removeMets(reducedModel,~keepMets);
end

if deleteMinMax==true
    %Get reactions that cannot carry fluxes. This should be done
    %algebraically if possible
    %Narrow bounds, such as those of a medium, are widened up to the largest
    %bound of the model. This lifts trace fluxes, such as those of vitamins,
    %above the flux that haveFlux requires. Forced fluxes are not changed
    wideModel=reducedModel;
    bounds=abs([reducedModel.lb;reducedModel.ub]);
    widest=max([1000;bounds(isfinite(bounds))]);
    canReverse=wideModel.lb<0;
    canForward=wideModel.ub>0;
    wideModel.lb(canReverse)=max(wideModel.lb(canReverse)*1000,-widest);
    wideModel.ub(canForward)=min(wideModel.ub(canForward)*1000,widest);
    I=~haveFlux(wideModel);
    
    %Remove reactions
    rxnsToDelete=setdiff(reducedModel.rxns(I),reservedRxns);
    deletedReactions=[deletedReactions; rxnsToDelete];
    reducedModel=removeReactions(reducedModel,rxnsToDelete);
    
    %Remove metabolites
    notInUse=orphanedMets(reducedModel);
    deletedMetabolites=[deletedMetabolites; reducedModel.mets(notInUse)];
    reducedModel=removeMets(reducedModel,notInUse);
end

if constrainReversible==true
    revs=find(reducedModel.rev);
    %getAllowedBounds treats an empty reaction list as all reactions
    if ~isempty(revs)
        [I,J]=getAllowedBounds(reducedModel,revs);
    
        I=abs(I);
        J=abs(J);
    
        %Get the "small" values
        K=I<10^-10;
        L=J<10^-10;
    
        %Keep the values where only one direction is zero (small)
        I(K==L)=[];
        J(K==L)=[];
        revs(K==L)=[];
    
        %Change the reversibility of the remaining reactions
        reducedModel.rev(revs(J>10^-10))=0; %Ignore reverse direction
        reducedModel.lb(revs(J>10^-10))=0;
    
        toSwitch=revs(I>10^-10); %Change directionality
        reducedModel=reverseRxns(reducedModel,reducedModel.rxns(toSwitch));
        reducedModel.rev(toSwitch)=0;
        reducedModel.lb(toSwitch)=0;
    end
end
if groupLinear==true
    if  suppressWarnings==false
        fprintf('NOTE: You have chosen to group linear reactions. This option does not keep track of gene/reaction associations when reactions are merged. Deleting all gene information\n');
    end
    
    reg=ravenModelFields();
    for field={reg(strcmp({reg.type},'gene')).name}
        if isfield(reducedModel,field{1})
            reducedModel.(field{1})=reducedModel.(field{1})([]);
        end
    end
    reducedModel.genes={};
    reducedModel.rxnGeneMat=sparse(numel(reducedModel.rxns),0);
    reducedModel.grRules=repmat({''},numel(reducedModel.rxns),1);
    
    %Convert the model to irreversible
    irrevModel=convertToIrrev(reducedModel);
    
    %Loop through and iteratively group linear reactions
    while 1
        %Get the banned reaction indexes. Note that the indexes will change
        %in each iteration, but the names will not as they will not be merged
        %with any other reaction
        bannedIndexes=getIndexes(irrevModel,reservedRxns,'rxns');
        
        %Select all metabolites that are only present as reactants/products
        %in one reaction
        singleNegative=find(sum(irrevModel.S<0,2)==1);
        singlePositive=find(sum(irrevModel.S>0,2)==1);
        
        %Retrieve the common metabolites
        common=intersect(singleNegative,singlePositive);
        
        mergedSome=false;
        
        %Loop through each of them and see if the reactions should be
        %merged
        for i=1:numel(common)
            involvedRxns=find(irrevModel.S(common(i),:));
            
            %Check so that one or both of the reactions have not been merged
            %already
            if numel(involvedRxns)==2 && isempty(intersect(bannedIndexes,involvedRxns))
                %Calculate how many times the second reaction has to be
                %multiplied before being merged with the first
                stoichRatio=abs(irrevModel.S(common(i),involvedRxns(1))/irrevModel.S(common(i),involvedRxns(2)));
                
                %Add the second to the first. A metabolite that cancels must not
                %keep a rounding residual as its coefficient
                old=irrevModel.S(:,involvedRxns(1));
                added=irrevModel.S(:,involvedRxns(2))*stoichRatio;
                merged=old+added;
                merged(abs(merged)<1e-10*max(abs(old),abs(added)))=0;
                irrevModel.S(:,involvedRxns(1))=merged;
                
                %Clear the second reaction
                irrevModel.S(:,involvedRxns(2))=0;
                
                %At this point the second reaction is certain to be deleted
                %in a later step and can therefore be ignored
                
                %Recalculate the bounds for the new reaction. This can be
                %problematic since the scale of the bounds may change
                %dramatically. Let the most constraining reaction determine
                %the new bound
                lb1=irrevModel.lb(involvedRxns(1));
                lb2=irrevModel.lb(involvedRxns(2));
                ub1=irrevModel.ub(involvedRxns(1));
                ub2=irrevModel.ub(involvedRxns(2));
                
                if lb2~=-inf
                    irrevModel.lb(involvedRxns(1))=max(lb1,lb2/stoichRatio);
                end
                if ub2~=inf
                    irrevModel.ub(involvedRxns(1))=min(ub1,ub2/stoichRatio);
                end
                
                %Then recalculate the objective coefficient. The resulting
                %coefficient is the weighted sum of the previous
                irrevModel.c(involvedRxns(1))=irrevModel.c(involvedRxns(1))+irrevModel.c(involvedRxns(2))*stoichRatio;
                
                %Iterate again
                mergedSome=true;
            end
        end
        
        %All possible reactions merged
        if mergedSome==false
            break;
        end
        
        %Now delete all reactions that involve no metabolites
        I=find(sum(irrevModel.S~=0,1)==0);
        
        %Remove reactions
        irrevModel=removeReactions(irrevModel,I);
        
        %Remove metabolites
        notInUse=orphanedMets(irrevModel);
        irrevModel=removeMets(irrevModel,notInUse);
    end
    
    reducedModel=irrevModel;
end
end

function I=orphanedMets(model)
%Metabolites that take part in no reaction, and can therefore be removed
%without changing what the model can do. Metabolites with a non-zero
%model.b are kept: b is a boundary condition on the metabolite, so removing
%the row would drop that constraint along with it.
I=sum(model.S~=0,2)==0 & ~any(model.b~=0,2);
end
