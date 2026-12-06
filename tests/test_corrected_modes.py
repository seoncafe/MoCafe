"""Checks for input boundaries, illumination, reflection and mesh coordinates."""
import argparse
import itertools
import math
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from astropy.io import fits
import h5py
import numpy as np


def parameters(*assignments):
    return "&parameters\n" + ",\n".join(assignments) + "\n/\n"


def compare_array(actual, expected, tolerance=1e-12):
    np.testing.assert_allclose(actual, expected, rtol=tolerance, atol=0)


class MoCafeRuns:
    def __init__(self, exe, root, mpi):
        self.exe = Path(exe).resolve()
        self.work = root
        self.mpi = mpi
        self.dust = root / "dust.dat"
        wave = np.geomspace(.08, 40., 48)
        np.savetxt(self.dust, np.c_[wave, 0*wave, 0*wave, 1e-21+0*wave])
        self.common = [
            "par%no_photons=8000", "par%iseed=7129", "par%use_master_slave=.false.",
            "par%distance_unit='pc'", "par%geometry='box'", "par%nx=2,par%ny=2,par%nz=2",
            "par%xmax=1.e-5,par%ymax=2.e-5,par%zmax=.5e-5", "par%taumax=0.",
            "par%nxim=3,par%nyim=3,par%dxim=1.e-5,par%dyim=1.e-5",
            "par%obsx=0.,par%obsy=0.,par%obsz=1.,par%distance=1.e3",
            "par%luminosity=3.828e25", "par%out_file='field.h5'", "par%save_direc0=.true.",
        ]
        self.sed = [
            "par%use_sed=.true.,par%lambda_min=.0912,par%lambda_max=.112,par%nlambda=8",
            f"par%kext_file='{self.dust}',par%tstar=1.e5",
        ]

    def deck(self, *extra, sed=False):
        return parameters(*self.common, *(self.sed if sed else []), *extra)

    def run(self, name, text, *, argument="run.in", message=None, ranks=1, directories=()):
        work = self.work/name
        work.mkdir()
        for directory in directories:
            (work/directory).mkdir(parents=True, exist_ok=True)
        command = [self.mpi, "-np", str(ranks), str(self.exe)]
        if argument is not None:
            path = work/argument
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(text)
            command.append(argument)
        trial = subprocess.run(command, cwd=work, capture_output=True, text=True, timeout=45,
                               env=dict(os.environ, OMP_NUM_THREADS="1"))
        output = trial.stdout+trial.stderr
        (work/"run.log").write_text(output)
        if message is None:
            assert trial.returncode == 0, (name, trial.returncode, output[-5000:])
        else:
            assert trial.returncode and message in output, (name, trial.returncode, output[-5000:])
        return work


def input_tests(run):
    basic = run.deck("par%no_photons=100")
    run.run("usage", "", argument=None, message="Usage:")
    run.run("first_group", "&wrong /\n"+basic, message="first group must be &parameters")
    run.run("after_slash", basic.rstrip()+" &wrong /\n", message="text after the closing slash")
    run.run("after_group", basic+"&wrong /\n", message="text after the closing slash")
    run.run("missing_slash", basic.replace("\n/\n","\n"), message="no closing slash")
    run.run("invalid_key", basic.replace("file_format","oops").replace("out_file","unknown"),
            message="&parameters:")
    for name, value, size, key in [
        ("short_key", "'hdf5     '",8,"file_format"),
        ("unquoted", "hdf5xxxxx",8,"file_format"),
        ("doubled_quote", "'hdf5''1234'",8,"file_format"),
        ("continued_value", "'hdf5\n12345'",8,"file_format"),
        ("array_value", "2*'point012345678901'",16,"src_geometry"),
        ("array_element", "'point012345678901'",16,"src_geometry(2)"),
        ("substring", "'abcde'",4,"file_format(1:4)"),
        ("long_path", "'"+("d"*200+"/")*5+"x"*20+"'",1024,"out_file"),
    ]:
        text = run.deck(f"par%{key}={value}", "par%no_photons=100")
        run.run(name,text,message=f"the key holds {size} characters")

    name = "n"*126
    path = "folder.in/"+"p"*135+"/"+name
    output = run.run("derive_name", basic.replace("par%out_file='field.h5'", "par%out_file=''"),
                     argument=path)
    assert (output/(name+"_obs.h5")).is_file()
    output = run.run("relative_output", run.deck(
        "par%out_file='nested/field.h5'", "par%save_jlam=.true.", "par%sightline_tau=.true.",
        "par%no_photons=150", sed=True), directories=["nested"], ranks=2)
    assert {p.name for p in (output/"nested").glob("*.h5")}=={"field.h5","field_jlam.h5","field_tau.h5"}
    assert not list(output.glob("*.h5"))
    output = run.run("fits_output", run.deck(
        "par%out_file='nested/field.h5'", "par%file_format='fits'", "par%sightline_tau=.true.",
        "par%no_photons=100"), directories=["nested"])
    assert {p.name for p in (output/"nested").glob("*.gz")}=={"field.fits.gz","field_tau.fits.gz"}
    deep = run.work/("d"*180)/("e"*180)/("f"*180)
    deep.mkdir(parents=True)
    data = deep/"data"
    data.symlink_to(run.exe.parent/"SEDust/data",target_is_directory=True)
    curve = deep/"extinction.dat"
    curve.write_bytes(run.dust.read_bytes())
    output=run.run("long_dust_paths",run.deck(
        f"par%sed_datadir='{data}',par%kext_file='{curve}'",
        "par%use_dustemis=.true.,par%save_jlam=.true.,par%dust_single_teq=.true.",
        "par%sed_NT=16,par%dust_no_photons=50,par%dust_niter=0",
        "par%no_photons=100,par%taumax=.2,par%out_file='nested/field.h5'",
        "par%allsky=.true.,par%allsky_nside=1,par%allsky_x=5.e-6",sed=True),directories=["nested"])
    assert (output/"nested/field_dustsed.h5").is_file()
    assert (output/"nested/field_allsky.h5").is_file()
    run.run("no_output_directory", run.deck("par%out_file='missing/field.h5'"),
            message="Output directory does not exist")
    run.run("lucy_needs_tally",run.deck("par%use_dustemis=.true.",sed=True),message="requires par%save_jlam")
    run.run("fully_filled",run.deck("par%file_format='hdf5    '"),
            message="par%file_format fills all characters")
    work=run.run("serial_master",run.deck("par%use_master_slave=.true.", "par%no_photons=100"))
    assert (work/"field.h5").is_file()
    run.run("cannot_create",run.deck("par%out_file='blocked.h5'", "par%no_photons=100"),
            message="Cannot create output file blocked.h5",directories=["blocked.h5"])
    run.run("missing_density",run.deck("par%density_file='absent.h5'"),
            message="Cannot open the density file absent.h5")
    run.run("missing_mesh",run.deck("par%grid_type='amr',par%amr_file='absent'"),
            message="io_resolve_filename: file not found")
    run.run("invalid_launch",run.deck("par%launch_sequence='unknown'"),message="launch_sequence")
    run.run("invalid_sed_bins",run.deck("par%nlambda=1",sed=True),message="nlambda must be >= 2")
    empty = run.work/"empty.fits"
    fits.writeto(empty,np.zeros((2,2,2)))
    run.run("empty_tauhomo",run.deck(f"par%density_file='{empty}',par%tauhomo=.5"),
            message="Cannot set tauhomo on an empty grid",ranks=2)
    print("PASS command arguments, namelist keys, HDF5 and FITS output directories, and Lucy error status",flush=True)


def total(path, name):
    with h5py.File(path/"field.h5") as data:
        return data[name+"/data"][...].astype(float).sum()


def external_tests(run):
    pixel = 1e-10*(math.pi/180)**2
    for geom,area,shape in (
        ("rec",8e-10,""),("sph",math.pi*1e-10,"par%rmax=1.e-5"),
        ("cyl",math.pi*1e-10,"par%rmax=1.e-5,par%geometry='cylinder'"),
    ):
        for sampling in ("random","sobol"):
            assignments=[f"par%source_geometry='external_{geom}'", "par%ext_intensity=.001",
                         f"par%launch_sequence='{sampling}'","par%qmc_seed=12345","par%no_photons=16000"]
            if shape:
                assignments.append(shape)
            work=run.run(f"{geom}_{sampling}",run.deck(*assignments,sed=True))
            analytic=.001*area/(1000**2*pixel)
            ratio=total(work,"Direct")/analytic
            assert abs(ratio-1)<.05,(geom,sampling,ratio)
            print("external",geom,sampling,"direct / vacuum",ratio,flush=True)

    axial=run.run("axial_sphere",run.deck("par%source_geometry='external_sph',par%ext_intensity=.001",
                  "par%rmax=1.e-5,par%taumax=.5", "par%obsx=2*0.,par%obsy=2*0.,par%obsz=1.,-1.",
                  "par%no_photons=14000",sed=True))
    sums=[]
    for path in sorted(axial.glob("field_0*.h5")):
        with h5py.File(path) as data:
            sums.append(data["Direct/data"][...].sum()/data["Direct0/data"][...].sum())
    assert len(sums)==2
    compare_array(sums[0],sums[1],2e-7)
    periodic=run.run("periodic_external",run.deck("par%source_geometry='external_rec',par%ext_intensity=.001",
                        "par%xy_periodic=.true.","par%launch_sequence='sobol',par%qmc_seed=12345,par%no_photons=8192",sed=True))
    analytic=.001*8e-10/(1000**2*pixel)
    compare_array(total(periodic,"Direct"),analytic,.01)

    def header_luminosity(path):
        with h5py.File(path/"field.h5") as data:
            return data["Direct"].attrs["TOT_LUM"]

    cube = ["par%source_geometry='external_rec',par%distance_unit=''",
            "par%xmax=1.,par%ymax=1.,par%zmax=1.,par%output_normalization='intensity'",
            "par%dxim=.1,par%dyim=.1,par%no_photons=128"]
    unit=run.run("unit_intensity_header",run.deck(*cube))
    compare_array(header_luminosity(unit),24*math.pi)
    absolute=run.run("absolute_intensity_header",run.deck(*cube,"par%ext_intensity=.001",sed=True))
    compare_array(header_luminosity(absolute),.024*math.pi)
    periodic_unit=run.run("periodic_unit_intensity_header",run.deck(*cube,"par%xy_periodic=.true."))
    compare_array(header_luminosity(periodic_unit),8*math.pi)

    long_pdf=run.work/("p"*150)
    long_pdf.mkdir()
    even=long_pdf/"even.dat"
    odd=long_pdf/"odd.dat"
    np.savetxt(even,[[-1,1],[0,1],[1,1]])
    np.savetxt(odd,[[-1,.5],[0,1],[1,1.5]])
    common=["par%source_geometry='external_sph',par%rmax=1.e-5",
            "par%nx=3,par%ny=3,par%nz=3,par%z_symmetry=.true.,par%no_photons=128"]
    run.run("long_even_angular_pdf",run.deck(*common,f"par%radiation_angular_PDF_file='{even}'"))
    run.run("uneven_angular_pdf",run.deck(*common,f"par%radiation_angular_PDF_file='{odd}'"),
            message="requires a z-even radiation_angular_PDF_file")
    print("PASS incident luminosity headers and long angular PDF paths",flush=True)


def source_tests(run):
    temperatures=[12000.,100000.]
    sources=["par%nsource=2,par%src_lum=1.e25,2.e25",
             f"par%src_tstar={temperatures[0]},{temperatures[1]}"]
    mixture=run.run("two_stars",run.deck(*sources,sed=True))
    components=[run.run(f"temperature_{i}",run.deck(f"par%tstar={t}",sed=True))
                for i,t in enumerate(temperatures)]
    def spectrum(work):
        with h5py.File(work/"field.h5") as data:
            return data["Source_lum/data"][...]
    reference=(spectrum(components[0])+2*spectrum(components[1]))/3
    compare_array(spectrum(mixture),reference,2e-12)
    for label,declaration in (
        ("uniform","par%nsource=2,par%src_lum=1.e25,2.e25,par%src_geometry=2*'uniform'"),
        ("gaussian","par%source_geometry='gaussian',par%source_zscale=1.e-5"),
        ("xbar","par%nsource=2,par%src_lum=1.e25,2.e25,par%src_geometry=2*'xbar',par%src_reff=2*4.e-7,par%rmax=4.e-6"),
    ):
        work=run.run(label,run.deck(declaration,"par%no_photons=2000"))
        assert np.isfinite(total(work,"Direct")) and total(work,"Direct")>0
    run.run("no_height",run.deck("par%source_geometry='gaussian'"),message="Stellar vertical scale height")
    print("PASS luminosity-weighted source spectra and finite source draws",flush=True)


def reflection_tests(run):
    for axes,positions,shape in (("xyz",[[0.,0.,0.],[.2e-5,0.,.1e-5],[.2e-5,.4e-5,.1e-5]],(5,5,5)),
                                 ("z",[[0.,0.,0.],[.2e-5,0.,.1e-5],[.2e-5,.4e-5,.1e-5]],(3,3,5))):
        reduced=[]
        explicit=[]
        for pos,lum in zip(positions,(2e25,1e25,1e25)):
            reduced.append((*pos,lum))
            select=[(x,) if x==0 or (axis<2 and axes=="z") else (-x,x) for axis,x in enumerate(pos)]
            explicit.extend([(*p,lum) for p in itertools.product(*select)])

        def catalog(rows):
            return [f"par%nsource={len(rows)}"]+[
                f"par%src_{key}="+",".join(map(str,values)) for key,values in zip(("x","y","z","lum"),zip(*rows))]
        common=["par%save_jlam=.true.","par%taumax=.5","par%albedo=.4","par%no_photons=32000"]
        setting="par%nx=3,par%ny=3,par%nz=3"
        reduced_run=run.run(f"{axes}_reduced",run.deck(*common,setting,f"par%{axes}_symmetry=.true.",*catalog(reduced),
                            f"par%src_tstar={len(reduced)}*1.e5",sed=True))
        full_run=run.run(f"{axes}_full",run.deck(*common,
                          f"par%nx={shape[0]},par%ny={shape[1]},par%nz={shape[2]}",*catalog(explicit),
                          f"par%src_tstar={len(explicit)}*1.e5",sed=True))
        for location in (reduced_run,full_run):
            with h5py.File(location/"field.h5") as data:
                compare_array(data["Direct"].attrs["taumax"],.5)
        with h5py.File(reduced_run/"field_jlam.h5") as f:
            assert f["J_lambda/data"].shape[:3]==(3,3,3)
        ratio=total(reduced_run,"Direct")/total(full_run,"Direct")
        assert abs(ratio-1)<.04,(axes,ratio)
        print("reflection",axes,"direct reduced/full",ratio,"luminosity",sum(x[3] for x in explicit),flush=True)
    alias=run.run("reflected_point_alias",run.deck("par%z_symmetry=.true.,par%zs_point=1.e-7",
                  "par%source_geometry='point_alias',par%no_photons=128"))
    with h5py.File(alias/"field.h5") as data:
        compare_array(data["Direct"].attrs["TOT_LUM"],2*3.828e25)
    run.run("reflected_point_alias_outside",run.deck("par%z_symmetry=.true.,par%zs_point=-1.e-7",
            "par%source_geometry='point_alias'"),message="fundamental-domain sources only")
    run.run("out_of_domain",run.deck("par%z_symmetry=.true.,par%nsource=1,par%src_z=-1.e-7,par%src_lum=1.e25"),
            message="fundamental-domain sources only")
    run.run("spiral_parity",run.deck("par%xyz_symmetry=.true.,par%source_geometry='exp_spiral',par%rmax=1.e-5",
            "par%source_zscale=1.e-6,par%source_rscale=1.e-6,par%spiral_m=2,par%spiral_amp=.4"),
            message="xyz_symmetry is incompatible with modulated exp_spiral")


def amr_tests(run):
    side=2.e-5
    mesh=run.work/"leaves.dat"
    coordinates=np.array(list(itertools.product((-.25*side,.25*side),repeat=3)))
    np.savetxt(mesh,np.c_[coordinates,np.ones(8),1e4*np.ones(8)],fmt=["%.17e"]*3+["%d","%.17e"],
               header=f"8 {side}",comments="")
    text=mesh.read_text().splitlines(keepends=True)
    mesh.write_text(text[0]+"\t# x y z level nH\n\n"+text[1]+"  ! Inline row marker\n"+"".join(text[2:]))
    config=[f"par%grid_type='amr',par%amr_file='{mesh}'", "par%sightline_tau=.true.,par%save_jlam=.true.",
            "par%source_geometry='uniform',par%taumax=.3"]
    work=run.run("amr_uniform",run.deck(*config,sed=True))
    with h5py.File(work/"field_jlam.h5") as f:
        compare_array(f["LeafXYZ/data"][...].T,coordinates,1e-14)
    with h5py.File(work/"field_tau.h5") as f:
        values=[]
        f.visititems(lambda name,obj: values.append(obj[...]) if name.endswith("/data") else None)
        assert np.isclose(np.max(values[0]),.6,rtol=5e-6),np.max(values[0])
    run.run("amr_odd_boundary",run.deck(*config,"par%z_symmetry=.true.",sed=True),
            message="AMR requires open boundaries")
    external=run.run("amr_external",run.deck(*config,"par%xmax=2.e-5,par%taumax=0.",
              "par%source_geometry='external_rec',par%ext_intensity=.001,par%rmax=5.e-6",sed=True))
    pixel=1e-10*(math.pi/180)**2
    direct=total(external,"Direct")
    analytic=.001*side**2/(1000**2*pixel)
    assert abs(direct/analytic-1)<.07,direct/analytic
    print("AMR external direct / vacuum",direct/analytic,flush=True)
    print("PASS five-column AMR mesh, observer sightline and boundary check",flush=True)


def clump_tests(run):
    clumps = run.work/"unit_sphere.fits"
    table=fits.BinTableHDU.from_columns([
        fits.Column(name="X",format="E",array=[0.]), fits.Column(name="Y",format="E",array=[0.]),
        fits.Column(name="Z",format="E",array=[0.]), fits.Column(name="R_CLUMP",format="E",array=[1.]),
        fits.Column(name="RHOKAP",format="E",array=[1.]),
    ])
    table.header["N_CLUMPS"]=1
    fits.HDUList([fits.PrimaryHDU(),table]).writeto(clumps)
    work=run.run("clump_external",run.deck("par%grid_type='clump',par%rmax=1.",
        f"par%clump_radius=1.,par%clump_input_file='{clumps}'",
        "par%distance_unit='',par%source_geometry='external_sph',par%ext_intensity=.001",
        "par%dxim=.12,par%dyim=.12,par%no_photons=24000,par%sightline_tau=.true.",sed=True))
    with h5py.File(work/"field_tau.h5") as data:
        tau=data["TAU_dust/data"][...]
    compare_array(tau[1,1],2.)
    assert np.count_nonzero(tau)==1, tau
    # Projected chord through a uniform sphere of unit radial optical depth.
    expected=(1-3*math.exp(-2))/2
    ratio=total(work,"Direct")/total(work,"Direct0")
    assert abs(ratio-expected)<.025,(ratio,expected)
    base=["par%grid_type='clump',par%rmax=1.,par%clump_radius=.5,par%clump_N_clumps=1",
          "par%clump_tau0=1.,par%clump_fully_inside=.true.,par%save_clump_info=.true.",
          "par%distance_unit='',par%no_photons=100"]
    free=run.run("central_clump",run.deck(*base))
    assert (free/"field_clumps.h5").is_file()
    run.run("impossible_cone",run.deck(*base,"par%cone_opening=30."),
            message="Clump radius leaves no space inside the cone")
    print("clump direct / vacuum",ratio,"analytic",expected,flush=True)


def python_map_tests(run):
    path=run.work/"dust_amr.h5"
    with h5py.File(path,"w") as data:
        data.create_dataset("Tdust/data",data=np.arange(8)+15.)
        data.create_dataset("Ldust/data",data=np.arange(8)+1.)
        data.create_dataset("LeafXYZ/data",data=np.arange(24).reshape(3,8))
    python=run.exe.parent/"python"
    sys.path.insert(0,str(python))
    from plot_dust_maps import slice2d
    image=np.arange(24).reshape(4,3,2)
    np.testing.assert_array_equal(slice2d(image,"x",1),image[:,:,1])
    np.testing.assert_array_equal(slice2d(image,"z",1),image[1,:,:])
    result=subprocess.run([sys.executable,str(python/"plot_dust_maps.py"),str(path),"-o",str(path.with_suffix(".pdf"))],
                          capture_output=True,text=True,timeout=30)
    assert result.returncode==0,result.stderr
    assert path.with_suffix(".pdf").stat().st_size>0
    print("PASS Cartesian x/z slices and eight-leaf dust plot",flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable",type=Path)
    parser.add_argument("--mpirun",default="mpirun")
    parser.add_argument("--keep",type=Path)
    args=parser.parse_args()
    if args.keep:
        args.keep.mkdir(parents=True,exist_ok=True)
        exercise(args,args.keep.resolve())
    else:
        with TemporaryDirectory(prefix="mocafe_reference_") as tmp:
            exercise(args,Path(tmp))


def exercise(args, work):
    run=MoCafeRuns(args.executable,work,args.mpirun)
    for test in (input_tests,external_tests,source_tests,reflection_tests,amr_tests,clump_tests,python_map_tests):
        test(run)


if __name__=="__main__":
    main()
