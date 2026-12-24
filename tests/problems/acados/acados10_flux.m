function flux = acados10_flux(i)
% Measured flux of the motor, from its two currents
    flux = [i(1) * -4.215858085639979e-3 + exp(i(2)^2 * -8.413493151721978e-5) * atan(i(1) * 1.416834085282644e-1) * 8.834738694115108e-1
            i(2) * 1.04488335702649e-2 + exp(i(1)^2 * (-1/72)) * atan(i(2)) * 6.649036351062812e-2];
end
