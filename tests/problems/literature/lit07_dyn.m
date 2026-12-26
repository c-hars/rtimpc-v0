function dx = lit07_dyn(x, u)
% x = [trolley position; cable length; swing angle; their rates], u = [trolley drive; hoist drive]
    dx = [x(4)
          x(5)
          x(6)
          u(1) + 17.2656*x(3)
          u(2)
          -(u(1) + 27.0756*x(3) + 2*x(5)*x(6)) / x(2)];
end
