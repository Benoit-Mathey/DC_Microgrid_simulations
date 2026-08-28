function F = equilibriumEquation(V,u,Rt,R,Beta,Zl,Pl, Il_add, Vc)

n = length(V);

Il = zeros(n,1);

for k = 1:n

    if V(k) >= Vc(k)

        % ZIP load
        Il(k) = V(k)/Zl(k,k) + Pl(k)/V(k)+ Il_add(k);

    else

        % Linearized constant-power load
        Il(k) = (1/Zl(k,k) + Pl(k)/Vc(k)^2)*V(k)+ Il_add(k);

    end

end

F = Rt\(u - V) ...
    - Beta*(R\(Beta'*V)) ...
    - Il;

end