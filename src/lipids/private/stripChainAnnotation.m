function name = stripChainAnnotation(name)
% stripChainAnnotation  Remove chain annotations such as '(1-16:0, 2-18:1)' or '(16:0)' from a name.
name = regexprep(name, '\s*\((?:\d+-)?\d+:\d+(?:,\s*(?:\d+-)?\d+:\d+)*\)', '');
name = strtrim(regexprep(name, '\s{2,}', ' '));
end
