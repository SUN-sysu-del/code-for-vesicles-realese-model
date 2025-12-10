function y=k1(miu,ES)%等效串联配位键弹簧刚度
kb=1*1e-9/1e-6;
kb=kb*4;
RC=7e-9;
ks=4*pi*RC*ES/7/(1-miu)/(1+miu);
y=kb.*ks./(kb+ks);
end