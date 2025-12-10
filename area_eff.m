function y=area_eff(r,sita)
y=2*pi.*r.^2.*(1+cos(sita))./sin(sita).^2;
end