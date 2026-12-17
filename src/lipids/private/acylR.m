function counts = acylR(label)
% acylR  Element counts of the alkyl part R of an acyl chain given as 'C:D', for example '16:0'.
%
% The acyl group is R-CO-; R of a chain with C carbons and D double bonds is
% C(C-1) H(2(C-1)+1-2D).

parts = sscanf(label, '%d:%d');
counts = struct('C', parts(1) - 1, 'H', 2 * (parts(1) - 1) + 1 - 2 * parts(2));
end
