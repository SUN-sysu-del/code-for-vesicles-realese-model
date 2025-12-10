function y=volume(r,sita)
y=pi.*r.^3./(12.*(sin(sita)).^3).*( 8+9*cos(sita)-cos(3.*sita) );
end