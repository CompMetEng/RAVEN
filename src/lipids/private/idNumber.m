function n = idNumber(id)
% idNumber  The part of an id after the first underscore, for example 'r_0123' gives '0123'.
k = find(id == '_', 1);
n = id(k+1:end);
end
