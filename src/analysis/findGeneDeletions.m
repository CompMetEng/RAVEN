function [genes, fluxes, originalGenes, details, grRatioMuts]=findGeneDeletions(model,varargin)
% findGeneDeletions  Delete genes and track the resulting fluxes.
%
% Deletes single genes or gene pairs, solves the model by FBA after each
% deletion, and returns the resulting fluxes. The output identifies gene
% deletion targets.
%
% Parameters
% ----------
% model : struct
%     a model structure.
%
% Name-Value Arguments
% --------------------
% testType : char
%     type of gene deletion (default "sgd"):
%
%     - "sgd" : single gene deletion
%     - "dgd" : double gene deletion
%
% Returns
% -------
% genes : double
%     a matrix with the genes that were deleted in each simulation (the
%     gene indexes in originalGenes). Each row corresponds to a column in
%     fluxes.
% fluxes : double
%     a matrix with the resulting fluxes. Double deletions that result in
%     an unsolvable problem have all zero flux. Single deletions that
%     result in an unsolvable problem are indicated in details instead. A
%     deletion that closes no reaction with a flux in the wild type has the
%     wild-type fluxes, which have the minimal sum of absolute fluxes.
% originalGenes : cell
%     the genes in the input model.
% details : double
%     a vector with one element per gene in originalGenes that states
%     whether the gene was deleted and why. Genes that only belong to
%     dead-end reactions, for example, are not deleted:
%
%     - 1 : deleted, and the problem was solved (a lethal deletion
%       with zero growth also gets 1)
%     - 2 : the single-deletion problem had no optimal solution
%       (infeasible or failed); fluxes and grRatioMuts are 0
%     - 3 : redundant (not assigned)
%     - 4 : involved in dead-end reaction
% grRatioMuts : double
%     growth rate ratio between mutated strain and wild type, matching the
%     originalGenes(genes) mutants. The elements do not map directly to
%     model.genes, unlike the output of COBRA getEssentialGenes. The
%     mapping to model.genes is obtained with:
%
%         grRatio=zeros(1,numel(model.genes));
%         grRatio(genes)=grRatioMuts;
%
% Notes
% -----
% One linear program is solved for each distinct set of reactions that the
% deletions close. None is solved for a set without flux in the wild type, or
% without flux after the deletion of one gene of a pair, as that solution is
% then also optimal for the set.
%
% Examples
% --------
%     [genes, fluxes, originalGenes, details, grRatioMuts]=...
%         findGeneDeletions(model,testType);

originalModel=model;
p=parseRAVENargs(varargin, {'testType',[]});
testType=p.testType;
if isempty(testType)
    testType='sgd';
else
    testType=char(testType);
end

%Check that the test type is correct
if ~strcmpi(testType,'sgd') && ~strcmpi(testType,'dgd')
    EM='Incorrect test type';
    error('RAVEN:badInput', '%s', EM);
end

originalGenes=model.genes;
details=zeros(numel(model.genes),1);

%First simplify the model to reduce the size
model=simplifyModel(model,true,false,true,true);
model=removeReactions(model,{},true,true); %Removes unused genes
details(~ismember(originalGenes,model.genes))=4;

[~, geneMapping]=ismember(model.genes,originalGenes);
%The wild-type fluxes with the smallest sum give the largest number of
%reactions without flux
[solWT,hsSol]=solveLP(model,1);
if isempty(solWT.x) || isinf(solWT.f)
    error('RAVEN:badInput','The model has no optimal solution without gene deletions: %s.',solWT.msg);
end
growthWT=solWT.f;

%The distinct solutions. The first column stands for problems without
%solution, the second is the wild type
nGenes=numel(model.genes);
solutions={sparse(numel(model.rxns),1); sparse(solWT.x)};
growth=[0 growthWT];
solutionOf=containers.Map('KeyType','char','ValueType','double');

%Do single deletion. This is done here since the double deletion depends
%on which single deletions could be solved (to reduce the size of the system)
ruleTrees=cellfun(@parseGrRule,model.grRules,'UniformOutput',false);
singles=ones(1,nGenes);
for i=1:nGenes
    closed=closedRxnsWithoutGenes(model,ruleTrees,i);
    singles(i)=solutionWithout(closed,2);
end
details(geneMapping(singles>1))=1;
details(geneMapping(singles==1))=2;
genes=geneMapping;
columns=singles;

%For double deletions
if strcmpi(testType,'dgd')
    %Check which genes have already been deleted in "sgd" analysis.
    I=find(singles>1);
    genesToModify=zeros(0,2);
    if numel(I)>1
        genesToModify=nchoosek(I,2);
    end
    genes=reshape(geneMapping(genesToModify),[],2);
    columns=ones(1,size(genesToModify,1));
    for i=1:size(genesToModify,1)
        closed=closedRxnsWithoutGenes(model,ruleTrees,genesToModify(i,:));
        columns(i)=solutionWithout(closed,[2 singles(genesToModify(i,:))]);
    end
end
fluxes=[solutions{:}];
fluxes=fluxes(:,columns);
grRatioMuts=growth(columns)/growthWT;

%Map back to the old model
[~, I]=ismember(model.rxns,originalModel.rxns);
temp=fluxes;
fluxes=sparse(numel(originalModel.rxns),numel(columns));
fluxes(I,:)=temp;

    function index=solutionWithout(closed,known)
        %Index of the solution without the closed reactions. The known
        %solutions belong to subsets of the closed reactions, so one of them
        %that has no flux in the closed reactions stays optimal.
        for index=known
            if ~any(abs(solutions{index}(closed))>1e-9)
                return;
            end
        end
        key=sprintf('%d,',closed);
        if isKey(solutionOf,key)
            index=solutionOf(key);
            return;
        end
        mutant=model;
        mutant.lb(closed)=0;
        mutant.ub(closed)=0;
        sol=solveLP(mutant,0,[],hsSol);
        index=1;
        if sol.stat==1
            solutions{end+1,1}=sparse(sol.x);
            growth(end+1)=sol.f;
            index=numel(solutions);
        end
        solutionOf(key)=index;
    end
end
