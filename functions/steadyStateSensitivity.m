function H = steadyStateSensitivity(Veq,Rt,R,Beta,Zl,Pl,Vc)

% Number of DGUs
n = length(Veq);

% Build dF/dV
J = -inv(Rt) - Beta*inv(R)*Beta';

for k = 1:n

    if Veq(k) >= Vc(k)

        J(k,k) = J(k,k) ...
               - 1/Zl(k,k) ...
               + Pl(k)/(Veq(k)^2);

    else

        J(k,k) = J(k,k) ...
               - 1/Zl(k,k) ...
               - Pl(k)/(Vc(k)^2);

    end

end

% dF/du
Fu = inv(Rt);

% dV*/du
Hv = -J \ Fu;

% dIt*/du
Hit = inv(Rt)*(eye(n)-Hv);

% dI*/du
Hi = -inv(R)*Beta'*Hv;

% Full Jacobian ds*/du
H = [Hit;
     Hi;
     Hv];

end