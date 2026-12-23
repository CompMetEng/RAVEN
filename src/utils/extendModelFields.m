function model=extendModelFields(model,type,source)
% extendModelFields  Append entries to every field of one entity type.
%
% Appends reactions, metabolites, genes or compartments to all fields in the
% ravenModelFields registry that the model has, and to S, rxnGeneMat and b,
% so that no field gets out of step with the ids. A new entry is a copy of an
% existing one or holds the default value of the field. The caller then sets
% the ids of the new entries and the values that differ.
%
% Parameters
% ----------
% model : struct
%     a model structure.
% type : char
%     the entity type to append: "rxn", "met", "gene" or "comp".
% source : double
%     vector with one element per new entry: the index of the entry to copy,
%     or 0 for an entry with default values.
%
% Returns
% -------
% model : struct
%     the model with numel(source) entries appended. A copied entry also has
%     a copied id, which the caller must replace.
%
% Examples
% --------
%     %Append a copy of reaction 5
%     model=extendModelFields(model,'rxn',5);
%     model.rxns{end}='R5_copy';
%     %Append two metabolites with default values
%     model=extendModelFields(model,'met',[0 0]);
%     model.mets(end-1:end)={'a_c';'b_c'};

type=char(type);
idFields=struct('rxn','rxns','met','mets','gene','genes','comp','comps');
if ~isfield(idFields,type)
    error('RAVEN:badInput','type must be "rxn", "met", "gene" or "comp".');
end
source=source(:);
nOld=numel(model.(idFields.(type)));
nNew=numel(source);
isCopy=source>0;
if any(source<0 | source>nOld | source~=round(source))
    error('RAVEN:badInput','source must hold indices of existing entries, or 0 for default values.');
end
if nNew==0
    return
end

reg=ravenModelFields();
reg=reg(strcmp({reg.type},type));
for i=1:numel(reg)
    name=reg(i).name;
    if ~isfield(model,name)
        continue
    end
    old=model.(name)(:);
    if iscell(old)
        new=cell(nNew,1);
        if ischar(reg(i).default)
            new(:)={''};
        end
        if strcmp(name,'subSystems') && any(cellfun(@iscell,old))
            %Nested in a model with several subsystems per reaction
            new(:)={{''}};
        end
    else
        new=repmat(cast(reg(i).default,'like',old),nNew,1);
    end
    new(isCopy)=old(source(isCopy));
    model.(name)=[old;new];
end

%The matrices, with one column of picks per copied entry
pick=sparse(source(isCopy),find(isCopy),1,nOld,nNew);
switch type
    case 'rxn'
        if isfield(model,'S')
            model.S=[model.S model.S*pick];
        end
        if isfield(model,'rxnGeneMat')
            model.rxnGeneMat=[model.rxnGeneMat;pick'*model.rxnGeneMat];
        end
    case 'met'
        if isfield(model,'S')
            model.S=[model.S;pick'*model.S];
        end
        if isfield(model,'b')
            model.b=[model.b;full(pick'*model.b)];
        end
    case 'gene'
        if isfield(model,'rxnGeneMat')
            model.rxnGeneMat=[model.rxnGeneMat model.rxnGeneMat*pick];
        end
end
end
