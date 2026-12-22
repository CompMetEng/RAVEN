function keys=inchiToKey(inchis)
% inchiToKey  Calculate the InChIKeys of InChI strings.
%
% Parameters
% ----------
% inchis : string
%     InChI strings, with or without the prefix "InChI=".
%
% Returns
% -------
% keys : string
%     the InChIKeys, "" for text that is not a standard InChI.
%
% Notes
% -----
% The first block of the key is a hash of the formula, connections and
% hydrogen layers, the second one of the other layers. The last letter gives
% the protonation. The method is described in the InChI technical manual.

inchis=string(inchis(:));
keys=strings(numel(inchis),1);
triplets=letterTriplets();
letters='ABCDEFGHIJKLMNOPQRSTUVWXYZ';
md=java.security.MessageDigest.getInstance('SHA-256');
for i=1:numel(inchis)
    tokens=regexp(char(inchis(i)),'^(?:InChI=)?1S/(.+)$','tokens','once');
    if isempty(tokens)
        continue
    end
    layers=strsplit(strtrim(tokens{1}),'/');
    %The main layer ends at the first layer other than c, h or q; the
    %protonation is not hashed
    isMain=true;
    major=layers{1};
    minor='';
    nProtons=0;
    for j=2:numel(layers)
        isMain=isMain && any(layers{j}(1)=='chq');
        if isMain
            major=[major '/' layers{j}]; %#ok<AGROW>
        elseif layers{j}(1)=='p' && isempty(minor)
            nProtons=str2double(layers{j}(2:end));
        else
            minor=[minor '/' layers{j}]; %#ok<AGROW>
        end
    end
    if ~isempty(minor) && numel(minor)<255
        minor=[minor minor]; %#ok<AGROW>
    end
    majorBits=hashBits(md,major);
    minorBits=hashBits(md,minor);
    key=[blockLetters(majorBits,4,triplets,letters) '-' blockLetters(minorBits,2,triplets,letters) 'SA-'];
    if abs(nProtons)>12
        key=[key 'A']; %#ok<AGROW>
    else
        key=[key letters(14+nProtons)]; %#ok<AGROW>
    end
    keys(i)=key;
end
end

function bits=hashBits(md,text)
%Bits of the SHA-256 hash, the lowest bit of each byte first
if ~isempty(text)
    md.update(unicode2native(text,'UTF-8'));
end
bytes=typecast(md.digest(),'uint8');
bits=double(reshape(bitget(repmat(bytes(:)',8,1),repmat((1:8)',1,numel(bytes))),1,[]));
end

function text=blockLetters(bits,nTriplets,triplets,letters)
%14 bits per triplet of letters, then 9 bits for two letters
text='';
for i=1:nTriplets
    value=bits(14*(i-1)+(1:14))*2.^(0:13)';
    text=[text triplets(value+1,:)]; %#ok<AGROW>
end
value=bits(14*nTriplets+(1:9))*2.^(0:8)';
text=[text letters(floor(value/26)+1) letters(mod(value,26)+1)];
end

function triplets=letterTriplets()
%All triplets in alphabetical order, without those that start with E and
%those from TAA to TTV
[c,b,a]=ndgrid('A':'Z','A':'Z','A':'Z');
triplets=[a(:) b(:) c(:)];
isLeftOut=triplets(:,1)=='E' | (triplets(:,1)=='T' & (triplets(:,2)<'T' | (triplets(:,2)=='T' & triplets(:,3)<='V')));
triplets=triplets(~isLeftOut,:);
end
