#!/usr/bin/env python3
"""Create and build a UCLA-ROMS case with any mix of features.

  python make_case.py CASE --grid grd.nc --N 100 --tiles 56x32 --dt 25 --ndtfast 44 --days 10 --on bulk,tides,rivers
  python make_case.py --list

Needs ROMS_ROOT set. Writes $PWD/CASE/{*.opt,case.in,run.sl,case.json}; --build compiles it there."""
import argparse,json,os,re,shutil,subprocess,sys
from netCDF4 import Dataset
FEATURES={
 'bulk':'ERA5-style bulk surface forcing (needs FRC: uwnd vwnd Tair qair rain lwrad swrad). Off = prescribed fluxes',
 'tides':'barotropic tides added at open boundaries (needs TIDE file). Leave OFF where the parent already has tides',
 'tidepot':'astronomical tidal potential in the interior (needs TIDE file)',
 'rivers':'river volume, heat and salt (needs RIVER file)',
 'dye':'two passive dyes, "gsdye" and "shelfdye" (needs them in INI and BRY; see prep/add_dyes.py)',
 'floats':'online particles, continuous seeding at uniform density',
 'uvbudget':'online momentum budget (window averages)',
 'tsbudget':'online heat and salt budgets (window averages)',
 'pflux':"online internal-tide pressure flux u'p' (also required to extract up, vp for a child)",
 'zslice':'fast output on depth slices (default 0.5, 5, 10, 25, 50, 100 m)',
 'surface':'hourly surface u, v, T, S (the "rnd" files of the 2 km run)',
 'fluxout':'surface stress, heat and freshwater flux as the ocean received them',
 'avg':'daily-average 3-D output',
 'obctune':'edge tuning from energy flux, obc_tuning (needs pflux, and up_*/vp_* in BRY; replaces SPONGE_TUNE of the 2 km run)',
 'extract':'save boundary data for a child nest (needs EDATA file)',
 'isoneutral':'tracer advection damping along density surfaces, ADV_ISONEUTRAL (the 2 km run used it)',
 'nonhydro':'nonhydrostatic solver (needs the NHMG library)'}
def sub(txt,**kv):
    for k,v in kv.items():
        txt,n=re.subn(r'(?m)^(\s*(?:logical|integer|real)[^!\n]*?\b'+k+r'\s*=\s*)([^!\n]*?)(\s*)(!.*)?$',lambda m:m[1]+str(v)+'   '+(m[4] or ''),txt); assert n==1,f'option {k}: {n} matches'
    return txt
def main():
    p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter); a=p.add_argument
    a('case',nargs='?'); a('--list',action='store_true'); a('--grid'); a('--N',type=int,default=100); a('--tiles',default='1x2',help='XIxETA'); a('--dt',type=float); a('--ndtfast',type=int,default=44); a('--days',type=float,default=10); a('--steps',type=int)
    a('--on',default=''); a('--theta',default='5,2,300',help='theta_s,theta_b,hc'); a('--ini',default='input/ini.nc'); a('--ini-rec',type=int,default=1); a('--bry',default='input/bry.nc',help='comma list'); a('--frc',default='input/frc.nc',help='comma list'); a('--tide',default='input/tide.nc'); a('--river',default='input/river.nc'); a('--edata',default='input/edata.nc')
    a('--ntides',type=int,default=10); a('--nriv',type=int); a('--his',type=float,default=21600.,help='snapshot interval, s'); a('--avg',type=float,default=86400.,help='averaging window for avg, s'); a('--rst',type=float,default=172800.); a('--budget',type=float,default=86400.,help='budget averaging window, s'); a('--sponge',type=float,default=20.,help='viscosity in the edge band, m2/s (20 was best at 200 m)'); a('--sponge-cells',type=int,default=15,help='width of that band in cells'); a('--floats-per-m3',type=float,default=1e-9); a('--ninfo',type=int,default=20); a('--tq-height',type=float,default=2.,help='height of air temperature and humidity in FRC, m'); a('--cluster',choices=['expanse','sycamore','longleaf'],default='sycamore'); a('--account',default='',help='Slurm account (needed on Expanse)'); a('--zob',type=float,default=.01,help='bottom roughness, m'); a('--ubind',type=float,default=.1); a('--hours',type=int,default=0,help='wall time'); a('--open',default='',help='open sides, e.g. EAST,SOUTH,NORTH; default: every side with water'); a('--build',action='store_true'); a('--nodes',type=int)
    o=p.parse_args()
    if o.list or not o.case: print('\n'.join(f'  {k:9s} {v}' for k,v in FEATURES.items())); return
    on=set(filter(None,o.on.split(','))); bad=on-set(FEATURES); assert not bad,f'unknown feature {bad}; use --list'
    R=os.environ['ROMS_ROOT']; S=R+'/src/'; K=os.path.dirname(os.path.abspath(__file__)); g=Dataset(o.grid); o.open=o.open or ','.join(s for s,e in dict(WEST=g['mask_rho'][:,0],EAST=g['mask_rho'][:,-1],SOUTH=g['mask_rho'][0],NORTH=g['mask_rho'][-1]).items() if e.max()>0); L,M=len(g.dimensions['xi_rho'])-2,len(g.dimensions['eta_rho'])-2; nx,ny=map(int,o.tiles.split('x')); F=lambda b:'.true.' if b else '.false.'
    C=o.case; os.makedirs(C+'/Compile',exist_ok=True); os.makedirs(C+'/input',exist_ok=True); os.makedirs(C+'/out',exist_ok=True); W=lambda n,t:open(f'{C}/{n}','w').write(t); rd=lambda n:open(S+n).read()
    for f in os.listdir(K+'/patches'): shutil.copy(f'{K}/patches/{f}',C)
    shutil.copy(R+'/Work/Makefile',C)
    flags=['SOLVE3D','UV_COR','UV_ADV','CURVGRID','SPHERICAL','MASKING','SALINITY','NONLIN_EOS','SPLIT_EOS','EXACT_RESTART','IMPLICIT_BOTTOM_DRAG','UV_VIS2','TS_DIF2','LMD_MIXING','LMD_KPP','LMD_BKPP','LMD_RIMIX','LMD_CONVEC','LMD_NONLOCAL']+['OBC_'+s for s in o.open.split(',')]+['OBC_M2FLATHER','OBC_M3ORLANSKI','OBC_TORLANSKI','Z_FRC_BRY','M2_FRC_BRY','M3_FRC_BRY','T_FRC_BRY','SPONGE']
    if on&{'tides','tidepot'}: flags.append('TIDES')
    if on&{'uvbudget','tsbudget','pflux'}: flags.append('DIAGNOSTICS')
    if 'bulk' in on: flags+=['BULK_FRC','SEA_ICE_NOFLUX']
    if 'isoneutral' in on: flags.append('ADV_ISONEUTRAL')
    if 'nonhydro' in on: flags.append('NHMG')
    W('cppdefs.opt','/* written by make_case.py; features: '+(' '.join(sorted(on)) or 'none')+' */\n#define NESTCASE\n#if defined NESTCASE\n'+''.join(f'#  define {f}\n' for f in flags)+'#endif\n#include "set_global_definitions.h"\n')
    nd=2 if 'dye' in on else 0
    W('param.opt',''.join(f'      integer, parameter :: {k}={v}\n' for k,v in dict(LLm=L,MMm=M,N=o.N,NP_XI=nx,NP_ETA=ny,NSUB_X=1,NSUB_E=1,nt_passive=nd,ntrc_bio=0,ntrc_salt=1,nt=2+nd).items()))
    ov=sub(rd('ocean_vars.opt'),wrt_file_rst='.true.',output_period_rst=int(o.rst),wrt_file_his='.true.',output_period_his=int(o.his),nrpf_his=4 if o.his>=21600 else 24,wrt_file_avg=F('avg' in on),output_period_avg=max(1,int(o.avg)),nrpf_avg=1)
    ov=re.sub(r'(wrt_avg_(?:R|O|Akv|Akt|Aks)\s*=)\s*\.true\.',r'\1.false.',ov)   # large and rarely used
    W('ocean_vars.opt',re.sub(r'wrt_W=\.false\.','wrt_W=.true.',ov))
    W('tides.opt',sub(rd('tides.opt'),ntides=o.ntides,bry_tides=F('tides' in on),pot_tides=F('tidepot' in on)))
    if o.nriv is None: o.nriv=len(Dataset(o.river).dimensions['nriver']) if 'rivers' in on and os.path.exists(o.river) else 1
    W('river_frc.opt',sub(rd('river_frc.opt'),river_source=F('rivers' in on),nriv=o.nriv))
    W('particles.opt',sub(rd('particles.opt'),floats=F('floats' in on),extra_space_fac=3.0,output_period=1800,ppm3=repr(o.floats_per_m3)))
    W('diagnostics.opt',sub(rd('diagnostics.opt'),diag_uv=F('uvbudget' in on),diag_trc=F('tsbudget' in on),diag_pflx=F('pflux' in on),output_period=max(1,int(o.budget)),nrpf=4))
    z=sub(rd('zslice_output.opt'),do_zslice=F('zslice' in on),output_period=3600,nrpf=24); z=re.sub(r'vecdep = \(/.*?/\)','vecdep = (/-0.5, -5.0, -10.0, -25.0, -50.0, -100.0/)',z); W('zslice_output.opt',z.replace('wrt_T_zsl = .false.','wrt_T_zsl = .true. '))
    W('random_output.opt',sub(rd('random_output.opt'),do_random=F('surface' in on),output_period=3600,nrpf=24))
    if o.sponge_cells!=15: sys.path.insert(0,K); from sponge_file import make; W('set_nudgcof.F',make(o.grid,S+'set_nudgcof.F',o.sponge_cells)[0])      # wider, and along open water only
    if 'surface' in on: shutil.copy(K+'/patches_optional/random_output.F',C)
    W('tq_height.opt',f'      parameter (blk_ZT={o.tq_height})\n      parameter (blk_ZQ={o.tq_height})\n')
    assert not('obctune' in on and 'pflux' not in on),'obctune needs pflux'
    W('obc_tune.opt',sub(rd('obc_tune.opt'),obc_tuning=F('obctune' in on)))
    W('surf_flux.opt',sub(rd('surf_flux.opt'),wrt_smflx=F('fluxout' in on),wrt_stflx=F('fluxout' in on),output_period=3600,nrpf=24))
    e=sub(rd('extract_data.opt'),do_extract=F('extract' in on)); W('extract_data.opt',re.sub(r"extract_file = '[^']*'",f"extract_file = '{o.edata}'",e))
    if nd:
        t=rd('tracers.opt').rstrip()+'\n'
        for n,l in (('gsdye','Gulf Stream water dye'),('shelfdye','shelf water dye')):
            t+='\n      itot=itot+1\n'+''.join('      '+q+'\n' for q in ('wrt_t(itot)=.True.','wrt_t_avg(itot)=.True.','wrt_t_dia(itot)=.False.',f"t_vname(itot)='{n}'","t_units(itot)='1'",f"t_lname(itot)='{l}'","t_tname(itot)='dye_time'",'t_ana_frc(itot)=0'))
        W('tracers.opt',t)
    if 'nonhydro' in on: W('nhmg_namelist',"&nhparam\n solver_prec=1.d-6, solver_maxiter=20, nsmall=8, ns_coarsest=40, ns_pre=3, ns_post=2, relax_method='RB', output_freq=100, surface_neumann=.false., netcdf_output=.false.\n/\n")
    files=list(dict.fromkeys(o.frc.split(',')+([o.tide] if on&{'tides','tidepot'} else [])+([o.river] if 'rivers' in on else [])+o.bry.split(','))); ts,tb,hc=o.theta.split(','); n=o.steps or round(o.days*86400/o.dt); grd='input/grd.nc'
    if not os.path.lexists(f'{C}/{grd}'): os.symlink(os.path.abspath(o.grid),f'{C}/{grd}')
    W('case.in',f"""title:
      {C}: {' '.join(sorted(on)) or 'base physics'}

time_stepping: NTIMES   dt[sec]  NDTFAST  NINFO
               {n}   {o.dt}   {o.ndtfast}   {o.ninfo}

S-coord: THETA_S,   THETA_B,    hc (m)
          {ts}   {tb}   {hc}

grid:  filename
     {grd}

forcing: filename
"""+''.join(f'     {f}\n' for f in files)+f"""
initial: NRREC  filename
          {o.ini_rec}
     {o.ini}

output_root_name:
     out/{os.path.basename(C)}

lateral_visc:   VISC2,    VISC4    [m^2/sec for all]
                 0.       0.

rho0:
      1027.4

v_sponge:           V_SPONGE [m^2/sec]
                   {o.sponge}

tracer_diff2: TNU2(1:NT)           [m^2/sec for all]
 {'0. '*(2+nd)}

bottom_drag:     RDRG [m/s],  RDRG2,  Zob [m],  Cdb_min, Cdb_max
                  0.E-4       0.0E-3   {o.zob}     1.E-4    1.E-2

gamma2:
                  1.D0

ubind: OBC binding velocity scale [m/s]
       {o.ubind}
""")
    np_=nx*ny; cl=o.cluster; per=dict(expanse=128,sycamore=192,longleaf=10**6)[cl]; nodes=o.nodes or -(-np_//per); cap=dict(expanse=48,sycamore=48,longleaf=168)[cl]; wall=o.hours or min(cap,int(2*L*M*o.N*o.days*86400/o.dt/(.4e6*np_)/3600)+1)   # twice the time expected at the speed of the 2 km run on Expanse (Dec 2026); Expanse holds the hours of the whole request
    if np_>999: assert 'digits=4' not in open(R+'/Tools-Roms/insert_node.F').read(),'partit in this copy of ROMS cannot split files for 1,000 or more processors: run scripts/01_setup_roms.sh again'
    if cl=='sycamore' and np_<48: print('note: the Sycamore batch partition takes 48 cores or more; use -p small below that')
    if cl=='expanse' and np_%128: print(f'note: Expanse charges whole nodes: {np_} processes are billed as {nodes*128} cores')
    part=dict(expanse='compute' if np_>=128 else 'shared',sycamore='batch',longleaf='general')[cl]
    mem=dict(expanse='#SBATCH --mem=0\n' if np_>=128 else f'#SBATCH --mem={2*np_}G\n',sycamore='#SBATCH --mem=0\n',longleaf=f'#SBATCH --mem={max(16,round(2.5e-6*L*M*o.N*1.5))}g\n')[cl]
    acct=f'#SBATCH --account={o.account or "YOUR_ACCOUNT"}\n' if cl=='expanse' or o.account else ''
    note=dict(expanse='Expanse: 128 cores per node, 48 h limit.',sycamore='Sycamore: 192 cores per node, 5 day limit.',longleaf='Longleaf: one node only. Choose --tiles to fit a node: sinfo -o "%P %c %m %D"')[cl]
    W('run.sl',f"""#!/bin/bash
#SBATCH -J {os.path.basename(C)}
#SBATCH -p {part}
#SBATCH -N {nodes}
#SBATCH -n {np_}
#SBATCH -t {wall}:00:00
{mem}{acct}#SBATCH -o %x.%j.out
# {note}
cd $SLURM_SUBMIT_DIR
[ -f "{os.path.dirname(K)}/scripts/env.sh" ] && source "{os.path.dirname(K)}/scripts/env.sh"
ulimit -s unlimited
${{MPIRUN:-mpirun}} -n {np_} ./roms case.in
""")
    json.dump(dict(case=C,features=sorted(on),L=L,M=M,N=o.N,tiles=[nx,ny],dt=o.dt,ndtfast=o.ndtfast,steps=n,theta=[float(ts),float(tb),float(hc)],grid=grd,ini=o.ini,ini_rec=o.ini_rec,bry=o.bry.split(','),frc=o.frc.split(','),tide=o.tide,river=o.river,edata=o.edata,ntides=o.ntides,nriv=o.nriv,open=o.open.split(',')),open(C+'/case.json','w'),indent=1)
    if o.build:
        os.path.exists(C+'/roms') and os.remove(C+'/roms')   # so that a failed build cannot pass for a good one
        r=subprocess.run('make > make.log 2>&1',shell=True,cwd=C); ok=os.path.exists(C+'/roms'); print(C,'built' if ok else 'BUILD FAILED, see make.log'); sys.exit(0 if ok else 1)
if __name__=='__main__': main()
