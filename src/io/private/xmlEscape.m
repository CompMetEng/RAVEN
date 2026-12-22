function text=xmlEscape(text)
% xmlEscape  Escape text (char or cell array of char) for use in XML.
%
% Escapes &, <, > and ", and removes the characters that XML 1.0 does not allow. An
% ampersand that starts an entity, as in "&amp;", is kept.
if ischar(text) && ~any(text<32 | text=='&' | text=='<' | text=='>' | text=='"')
    return
end
text=regexprep(text,'&(?!(amp|lt|gt|quot|apos|#\d+|#x[0-9a-fA-F]+);)','&amp;');
text=strrep(text,'<','&lt;');
text=strrep(text,'>','&gt;');
text=strrep(text,'"','&quot;');
%Tab, line feed and carriage return are allowed
text=regexprep(text,'[\x00-\x08\x0B\x0C\x0E-\x1F]','');
end
