function IDX = sga_fun(data, wvl)
    % X: (wavelengths x time)
    % k: valittavien aallonpituuksien määrä
    %wvl = 127;
    [n_wavelengths, ~] = size(data);

    D = pdist2(data, data, 'euclidean');
    
    % 1. Valitaan kaksi kaukaisinta pistettä
    [~, idx] = max(D(:));
    [idx1, idx2] = ind2sub(size(D), idx);
    
    IDX = [idx1, idx2];
    
    while length(IDX) < wvl
        remaining = setdiff(1:n_wavelengths, IDX);
        
        min_dist = zeros(length(remaining), 1);
        
        for i = 1:length(remaining)
            r = remaining(i);
            % etäisyys lähimpään valittuun
            d = min(D(r, IDX));
            min_dist(i) = d;
        end
        
        % valitaan maksimi
        [min_idx, max_idx] = max(min_dist(:));
        %disp([size(remaining), size(IDX)])
        IDX(end+1) = remaining(max_idx);
    end
end