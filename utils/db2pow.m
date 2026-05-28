function p = db2pow(db)
% DB2POW  Convert dB to linear power.
%   p = 10^(db/10)
p = 10 .^ (db / 10);
end
