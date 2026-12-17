function mass = formulaMass(counts)
% formulaMass  Molar mass in g/mol of a struct of element counts; R groups are not counted.
%
% The atomic masses are those of getBiomassFractions, so that the lipid coefficients and the
% biomass fractions agree. They are also the masses of the Python package
% raven_toolbox.lipids.

elem = {'C', 12.01; 'H', 1.008; 'N', 14.007; 'O', 15.999; ...
        'P', 30.974; 'S', 32.06; 'R', 0; ...
        'Fe', 55.845; 'K', 39.098; 'Na', 22.99; 'Cl', 35.45; ...
        'Mn', 54.938; 'Zn', 65.38; 'Ca', 40.078; 'Mg', 24.305; 'Cu', 63.546};
mass = 0;
names = fieldnames(counts);
for i = 1:numel(names)
    k = find(strcmp(elem(:,1), names{i}), 1);
    if isempty(k)
        error('lipids:unknownElement', 'Unknown element %s', names{i});
    end
    mass = mass + elem{k, 2} * counts.(names{i});
end
end
