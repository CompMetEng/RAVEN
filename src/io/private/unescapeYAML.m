function text=unescapeYAML(text,quote)
% unescapeYAML  Undo the escapes in the content of a quoted YAML scalar.
%
% text is the content without the surrounding quotes, as char, cell array of char or string
% array. quote is the quote character of the scalar: ' has only the escape '', " has escapes
% that start with a backslash.
if quote==''''
    text=strrep(text,'''''','''');
else
    %char(1) stands in for an escaped backslash, so that "\\n" is not read as a line break
    text=strrep(text,'\\',char(1));
    text=strrep(text,'\"','"');
    text=strrep(text,'\n',newline);
    text=strrep(text,'\r',char(13));
    text=strrep(text,'\t',char(9));
    text=strrep(text,char(1),'\');
end
end
