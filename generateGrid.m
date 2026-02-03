function outputGrid = generateGrid(lowerBound,upperBound,nGridPoints,type)

if strcmp(type,'linear') == 1
    baseGrid = linspace(0,1,nGridPoints)';
    outputGrid = lowerBound + baseGrid*(upperBound - lowerBound);
elseif strcmp(type,'top') == 1
    baseGrid1 = linspace(1,exp(1),nGridPoints)';
    baseGrid = log(baseGrid1);
    outputGrid = lowerBound + baseGrid*(upperBound - lowerBound);
elseif strcmp(type,'bottom') == 1
    baseGrid1 = linspace(1,exp(1),nGridPoints)';
    baseGrid = log(baseGrid1);
    outputGrid = flipud(upperBound - baseGrid*(upperBound - lowerBound));
elseif strcmp(type,'cheb') == 1
    baseGrid  = (1:nGridPoints)';
    outputGrid = 0.5*(lowerBound + upperBound) + 0.5*(lowerBound - upperBound)* ...
        cos((2*baseGrid - 1)/(2*nGridPoints)*pi);
else
    error('invalid type specified')
end

