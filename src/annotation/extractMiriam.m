function [miriams,extractedMiriamNames]=extractMiriam(modelMiriams,varargin)
% extractMiriam  Unpack MIRIAM annotations into a table.
%
% Unpacks metMiriams, rxnMiriams, geneMiriams or compMiriams into a cell
% array with one column per miriam name.
%
% Parameters
% ----------
% modelMiriams : cell
%     a miriam structure (for example model.metMiriams) for one or more
%     metabolites, reactions, genes or compartments.
%
% Name-Value Arguments
% --------------------
% miriamNames : cell or char
%     cell array with miriam names to be extracted (default 'all', which
%     extracts the annotation for all miriam names found in modelMiriams).
%
% Returns
% -------
% miriams : cell
%     a cell array with extracted miriams, with one row per entity and one
%     column per extracted miriam name. If several ids are available for
%     the same entity (metabolite, gene, reaction or compartment) and miriam
%     name, they are concatenated into one cell, separated by '; '.
% extractedMiriamNames : cell
%     cell array with extracted miriam names.
%
% Examples
% --------
%     [miriams, extractedMiriamNames] = extractMiriam(modelMiriams, miriamNames);

p=parseRAVENargs(varargin, {'miriamNames',[]});
miriamNames=p.miriamNames;
if isempty(miriamNames) || (ischar(miriamNames) && strcmp(miriamNames,'all'))
    extractAllTypes=true;
else
    extractAllTypes=false;
    miriamNames=convertCharArray(miriamNames);
end

%List all identifiers, with the entity (row) that each belongs to
hasMiriam=find(~cellfun(@isempty,modelMiriams(:)));
names=cell(numel(hasMiriam),1);
values=cell(numel(hasMiriam),1);
for i=1:numel(hasMiriam)
    miriam=modelMiriams{hasMiriam(i)};
    names{i}=miriam.name(:);
    values{i}=reshape(miriam.value(1:numel(miriam.name)),[],1);
end
row=repelem(hasMiriam(:),cellfun(@numel,names));
row=row(:); %a single entity gives a row vector
names=vertcat(cell(0,1),names{:});
values=vertcat(cell(0,1),values{:});

if extractAllTypes
    miriamNames=unique([{''};names]);
end
extractedMiriamNames=miriamNames;

%Fill one column per name; an entity can have several identifiers with one name
[uniqueNames,~,requested]=unique(miriamNames(:));
[isRequested,column]=ismember(names,uniqueNames);
isUsed=isRequested & ~cellfun(@isempty,values);
miriams=repmat({strjoin(cell(1,0),'; ')},numel(modelMiriams),numel(uniqueNames));
if any(isUsed)
    values=values(isUsed);
    [position,order]=sort(sub2ind(size(miriams),row(isUsed),column(isUsed)));
    values=values(order);
    first=find([true;diff(position)~=0]);
    last=[first(2:end)-1;numel(position)];
    miriams(position(first))=values(first);
    for i=find(last>first)'
        miriams{position(first(i))}=strjoin(values(first(i):last(i)),'; ');
    end
end
miriams=miriams(:,requested);
end
