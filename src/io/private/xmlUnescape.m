function text=xmlUnescape(text)
% xmlUnescape  Replace the predefined entities of XML by their characters.
if ~contains(text,'&')
    return
end
text=strrep(text,'&lt;','<');
text=strrep(text,'&gt;','>');
text=strrep(text,'&quot;','"');
text=strrep(text,'&apos;','''');
%The ampersand comes last, so that "&amp;lt;" gives "&lt;"
text=strrep(text,'&amp;','&');
end
