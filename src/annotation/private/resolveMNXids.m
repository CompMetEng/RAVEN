function [position,isDeprecated,successors]=resolveMNXids(ids,known,table)
% resolveMNXids  Find MetaNetX ids, and the successors of deprecated ones.
%
% Parameters
% ----------
% ids : string
%     MetaNetX ids of metabolites or reactions.
% known : string
%     the ids of all entries, ref.chem.id or ref.rxn.id.
% table : struct
%     the deprecated ids, ref.chemDepr or ref.rxnDepr.
%
% Returns
% -------
% position : double
%     index of each id in known, 0 if it is none.
% isDeprecated : logical
%     whether the id is a deprecated one.
% successors : cell
%     for a deprecated id the indexes of the entries that replace it, over all
%     steps.

[~,position]=ismember(ids,known);
isDeprecated=position==0 & ismember(ids,table.from);
[from,order]=sort(table.from);
to=table.to(order);
[from,first]=unique(from);
first=[first;numel(to)+1];
row=find(isDeprecated);
id=ids(row);
found=zeros(0,2);
for step=1:20
    [isFrom,group]=ismember(id,from);
    row=row(isFrom);
    group=group(isFrom);
    if isempty(row)
        break
    end
    next=arrayfun(@(k) to(first(k):first(k+1)-1),group,'UniformOutput',false);
    row=repeatRows(row,cellfun(@numel,next));
    id=vertcat(next{:});
    [isKnown,index]=ismember(id,known);
    found=[found;row(isKnown) index(isKnown)]; %#ok<AGROW>
    row=row(~isKnown);
    id=id(~isKnown);
end
found=unique(found,'rows');
successors=mat2cell(found(:,2),accumarray(found(:,1),1,[numel(ids) 1]),1);
end
