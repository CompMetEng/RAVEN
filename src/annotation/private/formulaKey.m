function [heavy,hydrogen]=formulaKey(formulas)
% formulaKey  The elements of formulas without hydrogen, as comparable text.
%
% Parameters
% ----------
% formulas : string or cell
%     chemical formulas, for example 'C6H12O6'.
%
% Returns
% -------
% heavy : string
%     the other elements and their counts in alphabetical order, for example
%     "C6 O6". A formula of hydrogen only keeps its hydrogen, and a formula
%     that is empty or has other text than elements and counts gives "".
% hydrogen : double
%     the number of hydrogen atoms, NaN where heavy is "".

formulas=string(formulas(:));
isFormula=~cellfun(@isempty,regexp(cellstr(formulas),'^([A-Z][a-z]?\d*(\.\d+)?)+$','once'));
hydrogen=nan(numel(formulas),1);
heavy=strings(numel(formulas),1);
rows=find(isFormula);
if isempty(rows)
    return
end
tokens=regexp(cellstr(formulas(rows)),'([A-Z][a-z]?)(\d*\.?\d*)','tokens');
row=repeatRows(rows,cellfun(@numel,tokens));
tokens=[tokens{:}];
tokens=vertcat(tokens{:});
count=str2double(tokens(:,2));
count(strcmp(tokens(:,2),''))=1;
[elements,~,element]=unique(tokens(:,1));
[key,~,group]=unique([row element],'rows');
count=accumarray(group,count);
isH=strcmp(elements(key(:,2)),'H');
hydrogen(rows)=0;
hydrogen(key(isH,1))=count(isH);
onlyH=accumarray(key(:,1),~isH,[numel(formulas) 1])==0;
keep=~isH | onlyH(key(:,1));
key=key(keep,:);
parts=string(elements(key(:,2)))+compose('%g',count(keep));
last=find([diff(key(:,1))~=0;true]);
first=[1;last(1:end-1)+1];
for i=1:numel(last)
    heavy(key(last(i),1))=join(parts(first(i):last(i))',' ');
end
end
