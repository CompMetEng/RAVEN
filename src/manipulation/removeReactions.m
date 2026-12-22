function reducedModel=removeReactions(model,rxnsToRemove,varargin)
% removeReactions  Delete a set of reactions from a model.
%
% Parameters
% ----------
% model : struct
%     a model structure.
% rxnsToRemove : cell or logical or double
%     either a cell array of reaction IDs, a logical vector with the same
%     number of elements as reactions in the model, or a vector of indexes
%     to remove.
%
% Name-Value Arguments
% --------------------
% removeUnusedMets : logical
%     remove metabolites that no remaining reaction uses (default false).
% removeUnusedGenes : logical
%     remove genes that no remaining reaction uses (default false).
% removeUnusedComps : logical
%     remove compartments that contain no metabolite. Takes effect only when
%     removeUnusedMets is true (default false).
%
% Returns
% -------
% reducedModel : struct
%     an updated model structure.
%
% Examples
% --------
%     reducedModel = removeReactions(model, rxnsToRemove, removeUnusedMets, ...
%         removeUnusedGenes, removeUnusedComps);

p=parseRAVENargs(varargin, {'removeUnusedMets',false; 'removeUnusedGenes',false; 'removeUnusedComps',false});
removeUnusedMets=p.removeUnusedMets;
removeUnusedGenes=p.removeUnusedGenes;
removeUnusedComps=p.removeUnusedComps;
if ~islogical(rxnsToRemove) && ~isnumeric(rxnsToRemove)
    rxnsToRemove=convertCharArray(rxnsToRemove);
end

reducedModel=model;
reg=ravenModelFields();

if ~isempty(rxnsToRemove) || removeUnusedMets || removeUnusedGenes
    indexesToDelete=getIndexes(model,rxnsToRemove,'rxns');
    
    %Remove reactions
    if ~isempty(indexesToDelete)
        rxnReg=reg(strcmp({reg.type},'rxn'));
        for ri_=1:numel(rxnReg)
            fname=rxnReg(ri_).name;
            if isfield(reducedModel,fname)
                reducedModel.(fname)(indexesToDelete)=[];
            end
        end
        if isfield(reducedModel,'S')
            reducedModel.S(:,indexesToDelete)=[];
        end
        if isfield(reducedModel,'rxnGeneMat')
            reducedModel.rxnGeneMat(indexesToDelete,:)=[];
        end
    end
    
    %Remove unused metabolites
    if removeUnusedMets==true
        if isfield(reducedModel,'S')
            [usedMets, ~]=find(reducedModel.S);
            unUsedMets=true(numel(reducedModel.mets),1);
            unUsedMets(usedMets)=false;
            reducedModel=removeMets(reducedModel,unUsedMets,false,false,false,removeUnusedComps);
        end
    end
    
    %Remove unused genes
    hasRxnGeneMat=isfield(reducedModel,'rxnGeneMat');
    if removeUnusedGenes==true && isfield(reducedModel,'genes') && (hasRxnGeneMat || isfield(reducedModel,'grRules'))
        %Find all genes that are not used
        if hasRxnGeneMat
            rxnGeneMat=reducedModel.rxnGeneMat;
        else
            [~, rxnGeneMat]=standardizeGrRules(reducedModel,true);
        end
        toKeep=full(any(rxnGeneMat,1))';

        geneReg=reg(strcmp({reg.type},'gene'));
        for ri_=1:numel(geneReg)
            fname=geneReg(ri_).name;
            if isfield(reducedModel,fname)
                reducedModel.(fname)=reducedModel.(fname)(toKeep);
            end
        end
        if hasRxnGeneMat
            reducedModel.rxnGeneMat=rxnGeneMat(:,toKeep);
        end
    end
else
    reducedModel=model;
end
end
