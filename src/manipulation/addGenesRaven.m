function newModel=addGenesRaven(model,genesToAdd)
% addGenesRaven  Add genes to a model.
%
% The function checks neither MIRIAM formats nor forbidden characters in gene ids.
%
% Parameters
% ----------
% model : struct
%     a model structure.
% genesToAdd : struct
%     the genes to add, which can have the following fields:
%
%     - genes : cell array with unique strings that identify each gene.
%       The characters allowed in SBML ids (mainly a-z, 0-9 and "_") are the
%       valid ones, but the function does not check them; they matter only for
%       export to SBML
%     - geneShortNames : cell array of gene abbreviations (optional,
%       default "")
%     - geneMiriams : cell array with MIRIAM structures (optional,
%       default [])
%     - proteins : cell array of the protein names associated with each gene
%       (optional, default "")
%
% Returns
% -------
% newModel : struct
%     an updated model structure.
%
% Examples
% --------
%     newModel = addGenesRaven(model, genesToAdd);

newModel=model;

if isempty(genesToAdd)
    return;
end

if ~isfield(genesToAdd,'genes')
    error('RAVEN:badInput','genes is a required field in genesToAdd');
end
genesToAdd.genes=convertCharArray(genesToAdd.genes);

if ~isfield(newModel,'genes')
    newModel.genes=cell(0,1);
    newModel.grRules=repmat({''},numel(newModel.rxns),1);
    newModel.rxnGeneMat=sparse(numel(newModel.rxns),0);
end

%Check that no gene ids are already present in the model
I=ismember(genesToAdd.genes,newModel.genes);
if all(I)
    warning('All genes in genesToAdd.genes are already present in model.genes');
    return
elseif any(I)
    warning('RAVEN:warning','%s',['The following genes are already present in model.genes and will therefore not be added: ', strjoin(genesToAdd.genes(I), ', ')])
    reg=ravenModelFields();
    for f={reg(strcmp({reg.type},'gene')).name}
        if isfield(genesToAdd,f{1})
            if numel(genesToAdd.(f{1}))~=numel(I)
                error('RAVEN:badInput','%s must have the same number of elements as genes.',f{1});
            end
            genesToAdd.(f{1})(I)=[];
        end
    end
end

newModel=appendEntries(newModel,'gene',genesToAdd);
end
