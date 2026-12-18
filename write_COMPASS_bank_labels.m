function LabelTable = write_COMPASS_bank_labels(Audit,outFile,force)
%WRITE_COMPASS_BANK_LABELS Write the label file required by GIFT's GUI.
%
% The file affects GIFT network-summary names only; it is not supplied to
% the MOO-ICAR objective.  Each prior receives exactly one display label.
% Multi-domain memberships are preserved as a combined label so that a
% component is not duplicated across GIFT summary groups.

arguments
    Audit table
    outFile (1,1) string
    force (1,1) logical = false
end
required = ["BankIndex","ExpandedDomains","PassedDomains"];
if ~all(ismember(required,string(Audit.Properties.VariableNames)))
    error('COMPASS:InvalidBankLabelAudit', ...
        'Bank audit lacks fields required to generate GIFT labels.');
end

membership = string(Audit.ExpandedDomains);
fallback = membership=="" | ismissing(membership);
membership(fallback) = string(Audit.PassedDomains(fallback));
membership(ismissing(membership) | membership=="") = "Unassigned";
membership = replace(membership,";"," + ");

labels = unique(membership,'stable');
lines = strings(numel(labels),1);
for k = 1:numel(labels)
    indices = double(Audit.BankIndex(membership==labels(k)));
    lines(k) = labels(k)+", "+join(string(indices),", ");
end

if isfile(outFile) && ~force
    existing = strip(readlines(outFile));
    existing = existing(strlength(existing)>0);
    if isequal(existing,lines)
        LabelTable = table(double(Audit.BankIndex),membership, ...
            'VariableNames',{'BankIndex','GIFTDisplayLabel'});
        return;
    end
    error('COMPASS:FrozenBankLabelConflict', ...
        'Refusing to overwrite a different frozen GIFT label file: %s',outFile);
end
writelines(lines,outFile);
LabelTable = table(double(Audit.BankIndex),membership, ...
    'VariableNames',{'BankIndex','GIFTDisplayLabel'});
end
