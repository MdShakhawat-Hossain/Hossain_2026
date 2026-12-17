function Y=GFP_LP(X,Fs,fc)
[z,p,k]=butter(3,fc/(Fs/2),'low'); [s,g]=zp2sos(z,p,k);
Y=filtfilt(s,g,double(X));
end
