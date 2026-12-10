function tf = QC66_SameFileID(a,b)
% Match recording identifiers by the exact YYMMDD_HH_MM_SS token.
a=char(string(a));b=char(string(b));
x=regexp(a,'\d{6}_\d{2}_\d{2}_\d{2}','match','once');
y=regexp(b,'\d{6}_\d{2}_\d{2}_\d{2}','match','once');
if isempty(x) || isempty(y)
    tf=strcmp(a,b);
else
    tf=strcmp(x,y);
end
end
