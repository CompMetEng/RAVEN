function model=appendEntries(model,type,entries)
% appendEntries  Append entries with given values to all fields of one entity type.
%
% type is "rxn", "met", "gene" or "comp". entries is a struct with a cell array of the ids
% of the new entries (rxns, mets, genes or comps) and any other field of ravenModelFields of that
% type. A field that entries lacks gets its default value for the new entries, and a field
% that the model lacks is created with the default value for the existing ones. S,
% rxnGeneMat and b get empty rows or columns.
idField=[type 's'];
nOld=numel(model.(idField));
nNew=numel(entries.(idField));
if nNew==0
    return
end
model=extendModelFields(model,type,zeros(nNew,1));
new=nOld+1:nOld+nNew;

reg=ravenModelFields();
reg=reg(strcmp({reg.type},type));
for i=1:numel(reg)
    name=reg(i).name;
    default=reg(i).default;
    %These index into comps, so an entry without a value goes to the first compartment
    if any(strcmp(name,{'rxnComps','geneComps'}))
        default=1;
    end
    if isfield(entries,name)
        values=entries.(name);
    elseif isfield(model,name)
        values=defaultValues(default,nNew);
    else
        continue
    end

    if ischar(values)
        values={values};
    elseif isstring(values)
        values=cellstr(values);
    elseif isstruct(values)
        values=num2cell(values);
    elseif iscell(values)
        isText=cellfun(@isstring,values);
        values(isText)=cellfun(@char,values(isText),'UniformOutput',false);
    end
    values=values(:);
    if numel(values)~=nNew
        error('RAVEN:badInput','%s must have the same number of elements as %s.',name,idField);
    end
    if ischar(default) && iscell(values)
        values(cellfun(@(x) isempty(x) && ~iscell(x),values))={''};
    end

    if ~isfield(model,name)
        model.(name)=defaultValues(default,nOld+nNew);
        if isequal(default,1) && nOld>0
            warning('RAVEN:warning','The model has no %s field. All existing %s are assigned to the first compartment.',name,idField);
        end
    end
    if strcmp(name,'subSystems')
        [model.subSystems,values]=matchNesting(model.subSystems,values);
    end
    model.(name)(new)=values;
end
end

function values=defaultValues(default,n)
if ischar(default)
    values=repmat({default},n,1);
elseif iscell(default)
    values=cell(n,1);
else
    values=repmat(default,n,1);
end
end

function [old,new]=matchNesting(old,new)
%subSystems holds either text or cells with text, for all reactions of a model
if any(cellfun(@iscell,new)) && ~any(cellfun(@iscell,old))
    new=nest(new);
    if all(cellfun(@isscalar,new))
        new=vertcat(new{:});
    else
        old=nest(old);
    end
elseif any(cellfun(@iscell,old))
    old=nest(old);
    new=nest(new);
end
end

function values=nest(values)
isFlat=~cellfun(@iscell,values);
values(isFlat)=cellfun(@(x) {x},values(isFlat),'UniformOutput',false);
end
