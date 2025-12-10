function y = osmotic_pressure(t,~)
% 定义分段函数
tc=1.4-0.1;%突变时间设置为0.05
tcc=7.4-0.1;%突变时间设置为0.05
m0=0.5e6;
An=m0/2.5;
am=1e3;
% y = m0+1*An.*(0.5.*(-1-atan(am.*(t/60-tc))./(pi/2)))-1*An.*(0.5.*(-1-atan(am.*(t/60-tcc))./(pi/2)));
y = m0+1.0*An.*(0.5.*(-1-atan(am.*(t/60-tc))./(pi/2)));
end

