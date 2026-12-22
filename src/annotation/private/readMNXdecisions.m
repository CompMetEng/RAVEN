function decisions=readMNXdecisions(file)
% readMNXdecisions  Read the decisions about MetaNetX ids from a file.
%
% Parameters
% ----------
% file : char
%     tab-separated file with the columns type ('met' or 'rxn'), name (the
%     metabolite name, with the metabolite id in parentheses if several
%     compounds have the name, or the reaction id), content (the formula or the
%     equation at the time of the decision), entry, decision ('accept',
%     'reject', 'none' or 'defer'), note and mnxref. The review page of
%     assignMetaNetXIDs saves this format. For a name and entry that occur
%     more than once the last row is used.
%
% Returns
% -------
% decisions : table
%     the rows of the file as string columns.

columns=["type" "name" "content" "entry" "decision" "note" "mnxref"];
lines=readlines(file,'Encoding','UTF-8');
lines=lines(strlength(lines)>0);
decisions=array2table(strings(0,numel(columns)),'VariableNames',cellstr(columns));
if isempty(lines)
    return
end
header=strip(split(erase(lines(1),char(65279)),char(9)))';
[isFound,position]=ismember(columns,header);
if ~all(isFound(1:5))
    error('RAVEN:assignMetaNetXIDs:decisionFile','%s lacks the columns: %s',file,strjoin(columns(~isFound & (1:7)<6),', '))
end
values=strings(numel(lines)-1,numel(columns));
for i=2:numel(lines)
    parts=split(lines(i),char(9))';
    parts(end+1:numel(header))="";
    values(i-1,isFound)=strip(parts(position(isFound)));
end
isValid=ismember(values(:,1),["met" "rxn"]) & ismember(values(:,5),["accept" "reject" "none" "defer"]);
if ~all(isValid)
    error('RAVEN:assignMetaNetXIDs:decisionFile','%s: row %d has an unknown type or decision.',file,find(~isValid,1)+1)
end
[~,last]=unique(values(:,[1 2 4]),'rows','last');
decisions=array2table(values(sort(last),:),'VariableNames',cellstr(columns));
end
