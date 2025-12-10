function y=Length(roulr,k1)%%等效弹簧拉伸长度
global roug;
k2=0.5*1e-9/1e-6;
l1=10e-9;
l2=22e-9;
y=(roulr.*k1.*l1+roug*k2*l2)./(roulr*k1+roug*k2);
end