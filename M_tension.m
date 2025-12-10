function y=M_tension(s,tension_cortex,s_ref)

global k s1 s2 sc;

sc=1.33*s_ref;
s2=1.2*sc;
s1=0.999*sc;

y1=k/2.*(s-s_ref)./s_ref-tension_cortex;

y2=k/2.*(s1-s_ref)./s_ref-tension_cortex;

y3=k/2.*(s1-s_ref)./s_ref-tension_cortex+1*k.*(exp(1*(s-s2)./s_ref)-1+exp(-1*(s-s2)./s_ref)-1);


% y=y1;
y=y1.*(s<=s1)+y2.*(s1<s & s<=s2)+y3.*(s>s2);
% y=y1.*(s<=1.0*sc)+y3.*(s>1.0*sc);
end
