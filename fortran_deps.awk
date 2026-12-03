# Module dependencies of the Fortran sources, for the Makefile.
#
#   awk -v srcdir=src -f fortran_deps.awk src/*.f90 | sort
#
# For every source it finds the modules it USEs and prints
#   srcdir/<file>.o: srcdir/<provider>.o ...
# where <provider> is the source that defines each module.  Modules that no
# source here defines (mpi, hdf5, omp_lib, ifport, the SEDust library) and
# intrinsic modules are left out.  Comments are removed before matching, and
# names are compared in lower case, as Fortran does.
function object(path,    base) {
    base = path
    sub(/^.*\//, "", base)
    sub(/\.[^.]*$/, "", base)
    return srcdir "/" base ".o"
}
{
    line = tolower($0)
    sub(/!.*/, "", line)
    obj = object(FILENAME)
    if (line ~ /^[ \t]*module[ \t]+[a-z_0-9]+[ \t]*$/) {
        name = line
        sub(/^[ \t]*module[ \t]+/, "", name)
        sub(/[ \t]*$/, "", name)
        provider[name] = obj
    } else if (line ~ /^[ \t]*use([ \t]|,|::)/) {
        if (line ~ /^[ \t]*use[ \t]*,[ \t]*intrinsic/) next
        name = line
        sub(/^[ \t]*use[ \t]*(::)?[ \t]*/, "", name)
        sub(/[^a-z_0-9].*$/, "", name)
        if (name != "") used[obj, name] = 1
    }
}
END {
    for (key in used) {
        split(key, part, SUBSEP)
        obj = part[1]
        name = part[2]
        if ((name in provider) && provider[name] != obj && !((obj, provider[name]) in seen)) {
            seen[obj, provider[name]] = 1
            deps[obj] = deps[obj] " " provider[name]
        }
    }
    for (obj in deps) print obj ":" deps[obj]
}
