function y=k_off(f)%配位键面密度解离速度
kBT=4*1e-12*1e-9;
ac=6*1e-10;
as=2*1e-10;
% ks0=1e-9;%此处有修改;
% kc0=1e-9;%此处有修改;
ks0=0.03^4/10;%此处有修改;
kc0=3^-4/10;%此处有修改;
y=kc0*exp(-ac*f/kBT)+ks0*exp(as*f/kBT);
end
