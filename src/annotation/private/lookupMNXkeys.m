function found=lookupMNXkeys(keys,row,table,nC,nE)
% lookupMNXkeys  Entries of MNXref for names or identifiers, as a matrix.
%
% Parameters
% ----------
% keys : string
%     the names or identifiers.
% row : double
%     the row of the matrix per key.
% table : struct
%     a lookup table of loadMNXref, for example ref.chemXref.
% nC, nE : double
%     the size of the matrix, compounds x entries.
%
% Returns
% -------
% found : double
%     sparse matrix with 1 for each entry that belongs to a key of the row.

[isKnown,position]=ismember(keys,table.key);
found=sparse(nC,nE);
if ~any(isKnown)
    return
end
position=position(isKnown);
row=row(isKnown);
n=table.first(position+1)-table.first(position);
index=repeatRows(table.first(position),n)+(0:sum(n)-1)'-repeatRows(cumsum([0;n(1:end-1)]),n);
found=spones(sparse(repeatRows(row(:),n),table.entry(index),1,nC,nE));
end
