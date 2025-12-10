function y=k_on(l)%配位键面密度结合速度
% kon0=0.2^4;%此处有修改
kon0=1e-4/20;%此处有修改
l1=10*1e-9;
lamuda=15*1e-9;
y=kon0*exp(-((l-l1)/lamuda).^2);
end
