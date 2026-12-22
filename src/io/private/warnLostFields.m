function warnLostFields(model,format,keptFields)
% warnLostFields  Warn about non-empty model fields that a file format does not hold.
%
% keptFields lists the fields of ravenModelFields that are written or that follow from
% written fields. The b vector counts as lost if it has a non-zero element.
reg=ravenModelFields();
names=setdiff([{reg.name},{'b'}],[keptFields(:);{'equations';'rev'}],'stable');
isLost=false(size(names));
for i=1:numel(names)
    if ~isfield(model,names{i})
        continue
    end
    value=model.(names{i})(:);
    if iscell(value)
        isLost(i)=any(~cellfun(@isempty,value));
    else
        isLost(i)=any(value~=0 & ~isnan(value));
    end
end
if any(isLost)
    warning('RAVEN:lostFields','%s',ravenList(['The following model fields cannot be stored in '...
        format ' format and are not in the file:'],names(isLost),false));
end
end
