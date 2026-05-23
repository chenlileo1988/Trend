
function X = load_city(fname, cityName)

    raw = [];

    try
        [~,~,raw] = xlsread(fname, 'all');
    catch
        raw = [];
    end

    if isempty(raw)
        [~,~,raw] = xlsread(fname);
    end

    bRow = -1;

    for r = 2:size(raw,1)

        v = raw{r,2};

        if ischar(v) && strcmpi(strtrim(v), cityName)
            bRow = r;
            break;
        end
    end

    if bRow < 0
        error('Could not find city %s in %s', cityName, fname);
    end

    nCols = size(raw,2);

    vals = nan(1, nCols-2);

    for c = 3:nCols

        v = raw{bRow,c};

        if isnumeric(v) && ~isempty(v)
            vals(c-2) = v;
        end
    end

    while ~isempty(vals) && isnan(vals(end))
        vals(end) = [];
    end

    nNaN = sum(isnan(vals));

    if nNaN > 0

        x = 1:numel(vals);

        good = ~isnan(vals);

        vals = interp1( ...
            x(good), ...
            vals(good), ...
            x, ...
            'linear', ...
            'extrap');
    end

    nMonths = numel(vals);

    nYears = floor(nMonths / 12);

    vals = vals(1:nYears*12);

    X = reshape(vals, 12, nYears).';
end
