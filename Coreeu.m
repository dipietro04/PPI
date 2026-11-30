clear all
close all
clc

B0 = 159.3;
p1 = 329.6;

eta1 = 0.6^(1/3);

d1 = 3*B0*exp(1.5*4.864*(1-eta1))*(1.5*4.864*(eta1-1)/eta1^1 -1/eta1^4);

pp = spline([eta1, 1], [d1 p1 0 -3*B0])
pp.coefs