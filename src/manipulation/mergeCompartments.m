function [model, deletedRxns, duplicateRxns]=mergeCompartments(model,varargin)
% mergeCompartments  Merge all compartments in a model.
%
% Parameters
% ----------
% model : struct
%     a model structure.
%
% Name-Value Arguments
% --------------------
% keepUnconstrained : logical
%     true to keep the unconstrained metabolites in a separate compartment "b"
%     (name "Unconstrained"). If they are merged, an exchange reaction between an
%     unconstrained metabolite and a metabolite of the same name has no net
%     stoichiometry after merging and is deleted (default false).
% deleteRxnsWithOneMet : logical
%     true to delete reactions that have one metabolite after merging and had more
%     before. Such reactions arise from reactions such as A[c] + B[c] => A[m]. Some
%     models balance hydrogen around each membrane with reactions like this
%     (default false).
% distReverse : logical
%     true to treat reactions with the same metabolites but different reversibility as
%     different reactions (default true).
%
% Returns
% -------
% model : struct
%     a model with all reactions in one compartment.
% deletedRxns : cell
%     the ids of the reactions deleted because they have one metabolite after merging.
% duplicateRxns : cell
%     one entry per reaction of the returned model: '' when no duplicate was merged
%     into it, otherwise the ids of the identical reactions from different
%     compartments that were removed into it, joined by ";".
%
% Examples
% --------
%     [model, deletedRxns, duplicateRxns] = mergeCompartments(model);
%
% Notes
% -----
% Merges all compartments into one compartment "s" (name "System"). The merged model
% can be used to test whether the network can synthesise all metabolites.
%
% Metabolites with the same name are merged into one. The merged metabolite
% keeps the id and the other fields of one of the copies: the copy that is
% already in compartment "s" if there is one, otherwise the copy whose id
% comes first in character code order (for example ACCOA_c before ACCOA_m).
% With keepUnconstrained only the copies that are not unconstrained are
% candidates. If the metabolite ids contain the compartment, the ids of merged
% metabolites can name a compartment that no longer exists.

p=parseRAVENargs(varargin, {'keepUnconstrained',false; 'deleteRxnsWithOneMet',false; 'distReverse',true});
keepUnconstrained=p.keepUnconstrained;
deleteRxnsWithOneMet=p.deleteRxnsWithOneMet;
distReverse=p.distReverse;

if ~isfield(model,'unconstrained')
    keepUnconstrained=false;
end

%Keep track of which reactions only contained one metabolite before the
%merging as they are probable exchange reactions.
if deleteRxnsWithOneMet==true
    reservedRxns=model.rxns(sum(model.S~=0,1)==1);
    if ~isempty(reservedRxns) && ~isfield(model,'unconstrained')
        %If there is no unconstrained field these reactions are probably
        %exchange reactions and shall be kept. If not then print a warning
        EM='There are reactions with only one metabolite. Cannot determine whether they are exchange reactions since there is no unconstrained field';
        warning('RAVEN:warning', '%s', EM);
    end
end

%Merge the copies of each metabolite name into the copy chosen as described in
%the Notes: one in compartment "s" before the others, then the id that sorts
%first. Unconstrained copies are left out if they are kept
[uNames,~,nameGroup]=unique(model.metNames);
nMets=numel(model.mets);
if keepUnconstrained==true
    candidates=find(model.unconstrained==0);
else
    candidates=(1:nMets)';
end
inMerged=reshape(strcmp(model.comps(model.metComps),'s'),[],1);
[~,byId]=sort(model.mets(candidates));
candidates=candidates(byId);
[~,byComp]=sort(~inMerged(candidates));
candidates=candidates(byComp);
[groups,first]=unique(nameGroup(candidates),'first');
mergeTo=zeros(numel(uNames),1);
mergeTo(groups)=candidates(first);

%Each row of S is added to the row of the copy that it is merged into
target=(1:nMets)';
target(candidates)=mergeTo(nameGroup(candidates));
model.S=sparse(target,(1:nMets)',1,nMets,nMets)*model.S;

%Remove all metabolites that are no longer used (with a bit of a trick)
model=removeReactions(model,{},true);

%Update all mets so that they are in compartment "s" with id "1"
model.compNames={'System'};
model.comps={'s'};
model.compOutside={''};
model.metComps=ones(numel(model.mets),1);
for field={'rxnComps','geneComps'}
    if isfield(model,field{1})
        model.(field{1})(:)=1;
    end
end
%The per-compartment MIRIAM annotations no longer apply once every
%compartment is merged into one, and leaving them would desync compMiriams
%from the rebuilt comps. Drop them.
if isfield(model,'compMiriams')
    model=rmfield(model,'compMiriams');
end

%Add exchange mets to another compartment "b" with id "2"
if keepUnconstrained==true
    model.compNames=[model.compNames; {'Unconstrained'}];
    model.comps=[model.comps; {'b'}];
    model.compOutside=[model.compOutside; {'s'}];
    model.metComps(model.unconstrained~=0)=2;
end

%Transport reactions on the form A <=> B will have been deleted by the
%merging. Remove those reactions
model=removeMets(model,{},false,true,true);

if deleteRxnsWithOneMet==true
    I=model.rxns(sum(model.S~=0,1)==1);
    
    %Delete the reactions that contain only one metabolite after the
    %merging but not before
    deletedRxns=setdiff(I,reservedRxns);
    model=removeReactions(model,deletedRxns,true,true);
else
    deletedRxns={};
end

%And then finally merge the identical reactions
[model, ~, duplicateRxns]=contractModel(model,distReverse);
end
