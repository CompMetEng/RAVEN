function repeated=repeatRows(values,count)
% repeatRows  Repeat each element of a column, also if it has one element only.
%
% repelem returns a row for a single element and stops if there is no count.
% This function returns a column in both cases.
%
% Parameters
% ----------
% values : any
%     column of values.
% count : double
%     number of repeats per value.
%
% Returns
% -------
% repeated : any
%     column with the repeated values.

if isempty(count)
    repeated=reshape(values([]),[],1);
    return
end
repeated=reshape(repelem(values(:),count(:)),[],1);
end
