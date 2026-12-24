function decisions=readMNXdecisions(file)
% readMNXdecisions  Read the decisions of the review pages from a file.
%
% Parameters
% ----------
% file : char
%     tab-separated file with the columns type ('met', 'rxn' or 'kegg'), name (the
%     metabolite name, with the metabolite id in parentheses if several
%     compounds have the name, or the reaction id), content (the formula or the
%     equation at the time of the decision), entry, decision ('accept',
%     'reject', 'none' or 'defer'), note, mnxref and modelChange ('yes' if the
%     model itself should change). The last three can be absent. For the type
%     'kegg', name is the KEGG id and entry the name of the metabolite. The review pages of
%     assignMetaNetXIDs and mapKEGGToModel save this format. Of several rows
%     with 'accept', 'none' or 'defer' for the same name and content the last is
%     used, and for the type 'kegg' also if the content differs.
%
% Returns
% -------
% decisions : table
%     the rows of the file as string columns.

columns=["type" "name" "content" "entry" "decision" "note" "mnxref" "modelChange"];
lines=readlines(file,'Encoding','UTF-8');
lines=lines(strlength(lines)>0);
decisions=array2table(strings(0,numel(columns)),'VariableNames',cellstr(columns));
if isempty(lines)
    return
end
header=strip(split(erase(lines(1),char(65279)),char(9)))';
[isFound,position]=ismember(columns,header);
if ~all(isFound(1:5))
    error('RAVEN:readMNXdecisions:format','%s lacks the columns: %s',file,strjoin(columns(~isFound & (1:numel(columns))<6),', '))
end
values=strings(numel(lines)-1,numel(columns));
for i=2:numel(lines)
    parts=split(lines(i),char(9))';
    parts(end+1:numel(header))="";
    values(i-1,isFound)=strip(parts(position(isFound)));
end
isValid=ismember(values(:,1),["met" "rxn" "kegg"]) & ismember(values(:,5),["accept" "reject" "none" "defer"]);
if ~all(isValid)
    error('RAVEN:readMNXdecisions:format','%s: row %d has an unknown type or decision.',file,find(~isValid,1)+1)
end
keys=values(:,1:4);
keys(values(:,5)~="reject",4)=""; %an object can have several rejected entries
keys(values(:,1)=="kegg",3)="";
[~,last]=unique([keys string(values(:,5)=="reject")],'rows','last');
decisions=array2table(values(sort(last),:),'VariableNames',cellstr(columns));
end
