function model = build_submarine_reduced_field()
%BUILD_SUBMARINE_REDUCED_FIELD Create a COMSOL 6.3 reduced-field model.
%
% This LiveLink for MATLAB script creates a spheroidal hull proxy in an air
% box. The hull's exterior is intended to use the 2-D Magnetic Shielding
% boundary condition; no 3-D steel volume mesh is created. Check the
% version-specific feature/property names in COMSOL 6.3 before solving.
%
% Background-field convention for this case: B_ext = [0, 0, -0.5 Gs].
% Thus H_ext,z = -0.5e-4/mu0_const A/m. The disturbance field to export is
% mu0_const*mfnc.redHx/y/z; do not export total B.

import com.comsol.model.*
import com.comsol.model.util.*

if exist('mphstart', 'file') ~= 2
    error('COMSOL LiveLink for MATLAB is not available on the MATLAB path.');
end
mphstart;

model = ModelUtil.create('SubmarineReducedField');
model.label('Submarine reduced-field forward model');
model.modelPath(pwd);

model.param.set('L_hull', '32[m]', 'Hull length');
model.param.set('R_hull', '2.5[m]', 'Main hull radius');
model.param.set('d_shell', '0.05[m]', 'Equivalent shell thickness');
model.param.set('mur_shell', '700', 'Shell relative permeability');
model.param.set('mu0_const', '4*pi*1e-7[H/m]', 'Vacuum permeability');
model.param.set('Bext_x', '0[T]', 'Background flux density x');
model.param.set('Bext_y', '0[T]', 'Background flux density y');
model.param.set('Bext_z', '-0.5e-4[T]', 'Background flux density z');
model.param.set('Hext_x', 'Bext_x/mu0_const', 'Background field Hx');
model.param.set('Hext_y', 'Bext_y/mu0_const', 'Background field Hy');
model.param.set('Hext_z', 'Bext_z/mu0_const', 'Background field Hz');

model.component.create('comp1', true);
model.component('comp1').geom.create('geom1', 3);
model.component('comp1').geom('geom1').lengthUnit('m');

% The ellipsoid provides the specified 32 m x 5 m x 5 m primary envelope.
% Replace it with the team's detailed submarine geometry when available.
model.component('comp1').geom('geom1').create('airbox', 'Block');
model.component('comp1').geom('geom1').feature('airbox').set('size', ...
    {'120[m]', '100[m]', '100[m]'});
model.component('comp1').geom('geom1').feature('airbox').set('pos', ...
    {'-60[m]', '-50[m]', '-50[m]'});

model.component('comp1').geom('geom1').create('hull', 'Ellipsoid');
model.component('comp1').geom('geom1').feature('hull').set('semiaxes', ...
    {'L_hull/2', 'R_hull', 'R_hull'});
model.component('comp1').geom('geom1').feature('hull').set('pos', ...
    {'0[m]', '0[m]', '0[m]'});

% Leave the hull as an internal interface. The shell is represented by a
% boundary condition, not by a meshed 0.05 m solid layer.
model.component('comp1').geom('geom1').create('airdomain', 'Difference');
model.component('comp1').geom('geom1').feature('airdomain').selection('input').set({'airbox'});
model.component('comp1').geom('geom1').feature('airdomain').selection('input2').set({'hull'});
model.component('comp1').geom('geom1').feature('airdomain').set('keepsubtract', 'on');
model.component('comp1').geom('geom1').run();

model.component('comp1').physics.create('mfnc', 'MagneticFieldsNoCurrents', 'geom1');
model.component('comp1').physics('mfnc').prop('FieldFormulation').set('fieldFormulation', 'reduced');

% Physics node/property labels vary between COMSOL releases and licenses.
% Create the intended feature here; select only the hull interface and
% confirm the thickness/permeability property names in the GUI before solve.
model.component('comp1').physics('mfnc').create('shield1', 'MagneticShielding', 2);
model.component('comp1').physics('mfnc').feature('shield1').label('Hull magnetic shielding');
model.component('comp1').physics('mfnc').feature('shield1').set('d', 'd_shell');
model.component('comp1').physics('mfnc').feature('shield1').set('mur', 'mur_shell');

model.component('comp1').variable.create('var1');
model.component('comp1').variable('var1').set('Bx_disturbance', 'mu0_const*mfnc.redHx', ...
    'Reduced-field disturbance Bx (T)');
model.component('comp1').variable('var1').set('By_disturbance', 'mu0_const*mfnc.redHy', ...
    'Reduced-field disturbance By (T)');
model.component('comp1').variable('var1').set('Bz_disturbance', 'mu0_const*mfnc.redHz', ...
    'Reduced-field disturbance Bz (T)');

model.study.create('std1');
model.study('std1').create('stat', 'Stationary');

fprintf(['Model geometry and reduced-field physics scaffold created.\n' ...
    'Before meshing/solving: in COMSOL verify Reduced Field, select only ' ...
    'the hull surface for Magnetic Shielding, confirm d_shell=0.05 m and ' ...
    'mur_shell=700, and set the uniform background H to [Hext_x,Hext_y,Hext_z].\n']);
end
