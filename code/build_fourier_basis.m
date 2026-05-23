function Phi = build_fourier_basis(M, K)

    u = (1:M).';
    Phi = zeros(M, K);

    Phi(:,1) = 1/sqrt(M);

    r = 1;
    col = 2;

    while col <= K

        Phi(:, col) = sqrt(2/M) * cos(2*pi*r*u/M);
        col = col + 1;

        if col > K
            break;
        end

        Phi(:, col) = sqrt(2/M) * sin(2*pi*r*u/M);
        col = col + 1;

        r = r + 1;
    end
end
