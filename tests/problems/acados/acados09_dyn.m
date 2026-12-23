function dx = acados09_dyn(x, u, wind)
% x = [generator speed; torsion speed (rad/s); generator angle; torsion angle (rad); blade pitch (deg); generator torque (10 kNm); desired blade pitch; desired generator torque]
% u = [rate of the desired blade pitch; rate of the desired generator torque]
% Equations and names as in acados's ocp_S03_SetupSysParameters.m and ocp_S04_SetupNonlinearStateSpaceDynamics.m
    persistent data spline
    if isempty(data)
        data = load('acados09_data.mat');
        spline = griddedInterpolant({data.y_St, data.x_St}, data.c_St', 'spline');
    end
    splineCMBL = spline;
    if ~isnumeric(x), splineCMBL = casadi.interpolant('Spline', 'bspline', {data.y_St, data.x_St}, reshape(data.c_St', 1, [])); end

    p_1 = 2;
    p_2 = 5091.5;
    p_3 = 0.35;
    p_4 = 1;
    p_5 = 63;
    p_6 = 2.0944;
    p_7 = 4.1888;
    p_8 = -1;
    p_9 = 31.5;
    p_10 = 3.55638e+07;
    p_11 = 5.0255e+06;
    p_12 = 970000;
    p_13 = 6.215e+07;
    p_14 = 8.67637e+08;
    p_15 = 2.5;
    p_16 = 50;

    GEN_agvelSt = x(1);  DT_agvelTorsSt = x(2);  GEN_agSt = x(3);  DT_agTorsSt = x(4);
    BLD_agPtchActSt = x(5);  GEN_trqActSt = x(6);  BLD_agPtchDesSt = x(7);  GEN_trqDesSt = x(8);
    BLD_agPtchGradDes = u(1);  GEN_trqGradDes = u(2);
    ENV_velEffWnd = wind;

    BLD1_agAzi = DT_agTorsSt+GEN_agSt;
    BLD2_agAzi = p_6+DT_agTorsSt+GEN_agSt;
    BLD3_agAzi = p_7+DT_agTorsSt+GEN_agSt;
    BLD1_velEff = ((p_3*cos(BLD1_agAzi)+p_4)^(0.2))*(ENV_velEffWnd);
    BLD2_velEff = ((p_3*cos(BLD2_agAzi)+p_4)^(0.2))*(ENV_velEffWnd);
    BLD3_velEff = ((p_3*cos(BLD3_agAzi)+p_4)^(0.2))*(ENV_velEffWnd);
    BLD1_agvel = DT_agvelTorsSt+GEN_agvelSt;
    BLD2_agvel = DT_agvelTorsSt+GEN_agvelSt;
    BLD3_agvel = DT_agvelTorsSt+GEN_agvelSt;
    BLD1_velTipRat = p_5*BLD1_agvel/BLD1_velEff;
    BLD2_velTipRat = p_5*BLD2_agvel/BLD2_velEff;
    BLD3_velTipRat = p_5*BLD3_agvel/BLD3_velEff;
    BLD1_agPtch = BLD_agPtchActSt;
    BLD2_agPtch = BLD_agPtchActSt;
    BLD3_agPtch = BLD_agPtchActSt;
    BLD1_frTanAero = p_2*BLD1_velEff^p_1*splineCMBL([BLD1_agPtch,BLD1_velTipRat]);
    BLD2_frTanAero = p_2*BLD2_velEff^p_1*splineCMBL([BLD2_agPtch,BLD2_velTipRat]);
    BLD3_frTanAero = p_2*BLD3_velEff^p_1*splineCMBL([BLD3_agPtch,BLD3_velTipRat]);
    dx = [(DT_agTorsSt*p_14+DT_agvelTorsSt*p_13-GEN_trqActSt*p_12)/(p_10+p_11)
          -(BLD1_frTanAero*p_8*p_9+BLD2_frTanAero*p_8*p_9+BLD3_frTanAero*p_8*p_9+DT_agTorsSt*p_14+DT_agvelTorsSt*p_13)/p_10
          -GEN_agvelSt*p_8
          -DT_agvelTorsSt*p_8
          p_15*(-BLD_agPtchActSt+BLD_agPtchDesSt)
          p_16*(-GEN_trqActSt+GEN_trqDesSt)
          BLD_agPtchGradDes
          GEN_trqGradDes];
end
