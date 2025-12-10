function y=velocity_en(k_en,tension0,a,b)
y=k_en./(1+exp((tension0-a)./b));
end
