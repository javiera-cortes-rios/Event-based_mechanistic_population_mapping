function start_pool(n)
if isempty(gcp('nocreate'))
    c = parcluster('Processes');
    d = tempname;
    mkdir(d);
    c.JobStorageLocation = d;
    c.NumWorkers = n;
    parpool(c,n);
end
end
