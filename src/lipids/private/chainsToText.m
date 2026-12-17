function text = chainsToText(chains)
% chainsToText  Join chain labels with ';', for example {'16:0','18:1'} gives '16:0;18:1'.
if isempty(chains)
    text = '';
else
    text = strjoin(chains, ';');
end
end
