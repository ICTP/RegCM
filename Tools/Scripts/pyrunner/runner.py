#!/usr/bin/env python3

import sys
import os
import re
import argparse
import string
import subprocess
from datetime import timedelta, datetime

submit=True
outnwf = 0
static_done = False
dynpft = False
extension = ""
scripts = os.path.dirname(os.path.realpath(__file__))
only_model = False
only_preproc = False
no_preproc = False
only_postproc = False
no_postproc = False
keep_files = False

parser = argparse.ArgumentParser(description = "Run a RegCM simulation",
        epilog = "Built to use SLURM.", allow_abbrev = True)
parser.add_argument("namelist", help = "Namelist file")
parser.add_argument("-c","--config", metavar = "regcm_config.yaml",
        default = "regcm_config.yaml",help = "Configuration file")
parser.add_argument("-i","--init", metavar = "YYYYMMDDHH",
        help = "Initial date in YYYYMMDDHH format")
parser.add_argument("-s","--start", metavar = "YYYYMMDDHH",
        help = "Start date in YYYYMMDDHH format")
parser.add_argument("-e","--end", metavar = "YYYYMMDDHH",
        help = "End date in YYYYMMDDHH format")
parser.add_argument("-d","--directory", metavar = "DIRECTORY",
        help = "Input/output directory", default = os.getenv("REGCM_IODIR"))
parser.add_argument("-m", "--makedir",
        help = "Create input/output directory (if not exist)",
        action = "store_true")
parser.add_argument("-opre","--only-preproc",
        help = "Run only the pre-processing (no model or postproc)",
        action = "store_true")
parser.add_argument("-npre","--no-preproc",
        help = "Don't run the pre-processing",
        action = "store_true")
parser.add_argument("-omdl","--only-model",
        help = "Run only the model stage (no preproc or postproc)",
        action = "store_true")
parser.add_argument("-opst","--only-postproc",
        help = "Run only the post-processing (no preproc or model)",
        action = "store_true")
parser.add_argument("-npst","--no-postproc",
        help = "Don't run the post-processing",
        action = "store_true")
parser.add_argument("-keep","--keep-files",
        help = "Do not remove original output file (enable for nesting into)",
        action = "store_true")
parser.add_argument("-nosub","--no-submit",
        help = "Do not submit the job. Just creates them :)",
        action = "store_true")
args = parser.parse_args()

def query(*command):
    "Output lines of a system command, empty if it is not available"
    try:
        out = subprocess.run(command, stdout = subprocess.PIPE,
                stderr = subprocess.DEVNULL, universal_newlines = True,
                timeout = 30)
    except (OSError, subprocess.TimeoutExpired):
        return [ ]
    return out.stdout.splitlines( )

def stop(message):
    print("Error. " + message)
    sys.exit(1)

def io_mode(config):
    "I/O mode of the configuration, None if there is no IO section"
    if not config.get("IO"):
        return None
    mode = str(config["IO"].get("Mode","serial")).lower( )
    if mode not in ("serial","parallel","async"):
        stop("IO Mode must be serial, parallel or async, not " + mode)
    return mode

def model_resources(config,mode):
    """Slurm options of the model job which depend on the partition and on the
    Slurm configuration. Stops if the partition cannot run the job."""
    sl = config["SLURM"]
    partition = sl["ModelPartition"]
    nodes = int(sl["ModelNodes"])
    ntasks = int(sl["ModelNtasks"])
    options = { }
    if sl.get("ModelQOS"):
        options["qos"] = sl["ModelQOS"]

    slurm = " ".join(x for x in query("scontrol","show","config")
            if x.startswith(("SelectType ","TaskPlugin ","TopologyPlugin ")))
    if "select/cons" in slurm:
        options["exclusive"] = True
        options["mem"] = "0"
    if "task/affinity" in slurm:
        options["mem_bind"] = "local"
        options["distribution"] = "block:block"
    if "topology/tree" in slurm:
        options["switches"] = "1@00:05:00"

    info = query("sinfo","-h","-p",partition,"-o","%X|%Y|%m|%G")
    if not info:
        print("Partition " + partition + " not found: resources not checked.")
        return options
    sockets, cores, memory, gres = info[0].split("|",3)
    cores = int(sockets.strip("+")) * int(cores.strip("+"))
    memory = int(memory.strip("+")) / 1024
    gpus = 0
    for item in gres.split(","):
        if item.startswith("gpu"):
            gpus = int(item.split("(")[0].split(":")[-1])

    limit = "".join(query("scontrol","show","partition",partition))
    limit = limit.partition("MaxNodes=")[2].split(" ")[0]
    has_qos = "qos" in options or re.search(r"(^|,)\s*(--qos|-q)",
            str(sl.get("Extra","")))
    if limit.isdigit( ) and nodes > int(limit) and not has_qos:
        allowed = ",".join(query("sacctmgr","-nP","show","assoc",
            "user=" + os.getenv("USER",""), "account=" + sl["Account"],
            "format=qos")).split(",")
        fits = [ ]
        for line in query("sacctmgr","-nP","show","qos",
                          "format=name,mintres,maxtres"):
            name, low, high = (line + "||").split("|")[:3]
            low = dict(x.split("=") for x in low.split(",") if x).get("node")
            high = dict(x.split("=") for x in high.split(",") if x).get("node")
            if name in allowed and low and int(low) <= nodes \
                    and nodes <= int(high or nodes):
                fits.append(name)
        stop("Partition " + partition + " allows " + limit + " nodes, " +
             str(nodes) + " requested. Set ModelQOS in the SLURM section." +
             (" Possible: " + ", ".join(fits) if fits else ""))
    threads = int(sl["ModelOMP"])
    if ntasks * threads > cores:
        stop(str(ntasks) + " tasks with " + str(threads) +
             " threads on a node, but " + partition + " has " +
             str(cores) + " cores.")
    if gpus:
        if ntasks > gpus:
            stop(str(ntasks) + " tasks on a node, but " + partition + " has " +
                 str(gpus) + " GPUs. Use one task for each GPU.")
        options["gres"] = "gpu:" + str(gpus)
    if mode == "async":
        if not gpus:
            stop("IO Mode async is for partitions with GPUs. " +
                 "Use parallel on " + partition + ".")
        # Cores for the writer thread next to the model.
        options["cpus_per_task"] = cores // ntasks
        if ntasks * float(config["IO"].get("AsyncMemoryGB",16)) > memory / 2:
            stop("The async output queues need more than half of the memory " +
                 "of a node. Reduce AsyncMemoryGB.")
    return options

def check_model(config,mode):
    "Check the model executable and its libraries before any job is created"
    binary = os.path.join(config["RegCM_Path"],"regcmMPI" + extension)
    script = ("module purge; source " + config["RegCM_Env"] + "; source " +
        os.path.join(scripts,"job_setup.sh") + "; CHECK_ON_LOGIN=yes; " +
        "check_stack " + (mode or "namelist") + " " + binary)
    try:
        out = subprocess.run(["bash","-lc",script], timeout = 120,
                stdout = subprocess.PIPE, stderr = subprocess.STDOUT,
                universal_newlines = True)
    except subprocess.TimeoutExpired:
        print("Software check took too long: left to the model job.")
        return
    print("\n".join(x for x in out.stdout.splitlines( )
        if x.startswith("[job_setup]") or out.returncode))
    if out.returncode:
        stop("The model cannot run with this configuration.")

def launch(slurm,command,io,name,d1,d2):
    """Add the last command, submit the job if requested and keep a copy of the
    script. Returns the job id, 0 if the job is not submitted."""
    slurm.set_shell("/bin/bash")
    slurm.add_cmd(command)
    job_id = slurm.sbatch(verbose = True) if submit else 0
    tag = str(job_id) if submit else d1 + "." + d2
    with open(os.path.join(io,"jobs",name + "." + tag + ".job"),"w") as f:
        f.write(slurm.script(convert = False))
    return job_id

def read_date(value,dates,key,option):
    "Date of a command line option, or of the namelist if it is not given"
    if value is None:
        value = str(dates[key])
        option = key + " in the namelist"
    try:
        if len(value) == 10:
            return datetime.strptime(value,"%Y%m%d%H")
    except ValueError:
        pass
    stop(option + " " + value + " is not a date in YYYYMMDDHH format.")

def parse_step(t1,step):
    from dateutil.relativedelta import relativedelta
    global outnwf
    match = re.match(r"([1-9]\d*)\s*([ymd])",str(step))
    if not match:
        stop("Step " + str(step) + " is not a number of years, months or " +
             "days, for example 1y, 6m or 10d.")
    value = int(match.group(1))
    if match.group(2) == "y":
        outnwf = 0
        return t1 + relativedelta(years = value)
    if match.group(2) == "m":
        outnwf = 0
        return t1 + relativedelta(months = value)
    outnwf = 1
    return t1 + relativedelta(days = value)

def output_dates(outnwf,d1,d2):
    """Dates of the output files the model opens from d1 to d2: one each
    outnwf days, or if it is 0 one at the start and one at each new month"""
    from dateutil.relativedelta import relativedelta
    dates = [ ]
    while d1 < d2:
        dates.append(d1.strftime("%Y%m%d%H"))
        if outnwf:
            d1 = d1 + timedelta(days = abs(outnwf))
        else:
            d1 = d1.replace(day = 1, hour = 0) + relativedelta(months = 1)
    return dates

def omit(cordex,lists,names,reason):
    "Remove variables which the model does not write from the CORDEX lists"
    for key in lists:
        listed = [x.strip( ) for x in cordex[key].split(",")]
        found = [x for x in names if x in listed]
        if found:
            print("The model writes " + ", ".join(found) + " only with " +
                  reason + ": removed from " + key + ".")
            cordex[key] = ",".join(x for x in listed if x not in names)

def check_post(config,namelist,date0,date1,date2):
    """Remove the CORDEX variables which the model does not write, and warn if
    the CORDEX monthly means will not cover whole months"""
    cordex = config["CORDEX"]
    srf = ("core_srfvars","tier1_srfvars","tier2_srfvars")
    atm = ("tier1_atmvars",)
    physics = namelist["physicsparam"]
    schemes = [str(physics.get(x,"emanuel")).strip( ).lower( )
            for x in ("cumulus_land","cumulus_ocean")]
    if any(x in ("none","frictionless","shallow") for x in schemes):
        omit(cordex,srf,["prc"],"a convection scheme over land and ocean")
    outparam = namelist["outparam"]
    if not outparam.get("ifcordex",False):
        omit(cordex,atm,["mrsol","tsl"],"ifcordex = .true.")
        omit(cordex,srf,["cape","cin","li"],"ifcordex = .true.")
        if outparam.get("ifshf",False):
            omit(cordex,srf,["prw"],"ifcordex = .true. or ifshf = .false.")
    if "CLM45" not in extension:
        omit(cordex,atm,["tsl"],"CLM45")
        omit(cordex,srf,["hfso"],"CLM45")
    # Each output file replaces the monthly means of the file before if both
    # have days of the same month.
    dates = [ ]
    d1 = date1
    while d1 < date2:
        d2 = min(parse_step(d1,config["SLURM"]["Step"]),date2)
        dates += output_dates(namelist["outparam"]["outnwf"],d1,d2)
        d1 = d2
    if date0 == date1:
        dates = dates[1:]
    if any(not x.endswith("0100") for x in dates):
        print("Warning. Some months are divided between output files: their " +
              "CORDEX monthly means cover only the last file. Use steps of " +
              "whole months from the first day of a month, and outnwf = 0.")

def runner(args):
    "Run the regcm model using a namelist from start_date to end_date"
    import f90nml
    import yaml
    global extension , keep_files , submit
    global only_model, only_preproc, only_postproc
    global no_preproc, no_postproc
    global static_done, dynpft

    only_preproc = args.only_preproc
    no_preproc = args.no_preproc
    no_postproc = args.no_postproc
    only_model = args.only_model
    only_postproc = args.only_postproc
    keep_files = args.keep_files
    submit = not args.no_submit

    if not args.directory:
        print("An output directory must be defined.")
        print("Either define it as argument or as REGCM_IODIR environment.")
        sys.exit(1)
    iodir = os.path.abspath(args.directory)

    namelist_file = args.namelist
    try:
        namelist = f90nml.read(namelist_file)
    except:
        print("Error. First argument not a fortran namelist.")
        sys.exit(1)

    domain = namelist["terrainparam"]["domname"]
    gcmdata = namelist["globdatparam"]["dattyp"].strip( )

    dates = namelist["restartparam"]
    date0 = read_date(args.init,dates,"mdate0","--init")
    date1 = read_date(args.start,dates,"mdate1","--start")
    date2 = read_date(args.end,dates,"mdate2","--end")

    oneday = timedelta(days = 1).total_seconds()
    period = timedelta(days = (date2-date1).days).total_seconds( )
    if period < oneday:
        print("Final date is less than one day after initial date")
        sys.exit(-1)
    date2 = date1 + timedelta(days = period//oneday)

    try:
        with open(args.config,"r") as f:
            config = yaml.safe_load(f)
    except:
        print("Cannot open configuration file " + args.config)
        sys.exit(1)

    print("Init at  : " + str(date0))
    print("Start at : " + str(date1))
    print("Stop at  : " + str(date2))

    if not os.path.isdir(iodir):
        if args.makedir:
            os.mkdir(iodir)
        else:
            print("Asked not to create the output directory.")
            print("Bailing out.")
            sys.exit(1)
    if not os.path.isdir(iodir):
        print("IODIR error : " + iodir + " is not an existing directory.")
        sys.exit(1)

    icbcpath = os.path.join(iodir,gcmdata,domain,"input")
    outpath = os.path.join(iodir,gcmdata,domain,"output")

    extension = "_".join(config["RegCM_Conf"].translate(
                str.maketrans("", "", string.whitespace)).split(","))
    dynpft = "DYNPFT" in extension

    namelist["terrainparam"]["dirter"] = icbcpath
    namelist["globdatparam"]["dirglob"] = icbcpath
    namelist["outparam"]["dirout"] = outpath
    namelist["terrainparam"]["inpter"] = config["RegCM_Data"]
    namelist["globdatparam"]["inpglob"] = config["RegCM_Data"]
    namelist["physicsparam"]["radclimpath"] = os.path.join(
           config["RegCM_Data"],"MERRA2","OPPMONTH")

    mode = io_mode(config)
    if mode:
        if mode != "serial":
            namelist["outparam"]["do_parallel_netcdf_in"] = True
        namelist["outparam"]["do_parallel_netcdf_out"] = (mode == "parallel")
    if not (only_preproc or only_postproc):
        config["ModelOptions"] = model_resources(config,mode)
        check_model(config,mode)

    os.makedirs(icbcpath, exist_ok = True)
    os.makedirs(outpath, exist_ok = True)
    os.makedirs(os.path.join(iodir,"namelists"), exist_ok = True)
    os.makedirs(os.path.join(iodir,"logs"), exist_ok = True)
    os.makedirs(os.path.join(iodir,"jobs"), exist_ok = True)
    os.makedirs(os.path.join(iodir,gcmdata,domain,"postproc"), exist_ok = True)

    if date0 != date1:
        static_done = True

    mdate0 = datetime.strftime(date0,"%Y%m%d%H")
    temp1 = date1
    temp2 = parse_step(date1, config["SLURM"]["Step"])
    if "outnwf" not in namelist["outparam"]:
        namelist["outparam"]["outnwf"] = outnwf
    if not (only_preproc or only_model or no_postproc):
        check_post(config,namelist,date0,date1,date2)
    icbc_jobid = 0
    model_jobid = 0
    post_jobid = 0
    with open(os.path.join(iodir,
           namelist["terrainparam"]["domname"]+"_namelist.yaml"),"w") as f:
        yaml.dump(namelist.todict( ),f)

    namelist["restartparam"]["mdate0"] = int(mdate0)

    # With DYNPFT each step rewrites the surface files, which the model of the
    # step before reads during its run: its ICBC job waits for that model.
    while temp2 < date2:
        mdate1 = datetime.strftime(temp1,"%Y%m%d%H")
        mdate2 = datetime.strftime(temp2,"%Y%m%d%H")
        if mdate0 == mdate1:
            namelist["restartparam"]["ifrest"] = False
        else:
            namelist["restartparam"]["ifrest"] = True
        namelist["restartparam"]["mdate1"] = int(mdate1)
        namelist["restartparam"]["mdate2"] = int(mdate2)
        namelist["globdatparam"]["gdate1"] = int(mdate1)
        namelist["globdatparam"]["gdate2"] = int(mdate2)
        icbc_jobid = icbcrun(config,namelist,mdate1,mdate2,iodir,
                model_jobid if dynpft and model_jobid else icbc_jobid)
        model_jobid = regcmrun(config,namelist,mdate1,mdate2,iodir,
                icbc_jobid,model_jobid)
        post_jobid = postrun(config,namelist,mdate1,mdate2,iodir,
                model_jobid,post_jobid)
        temp1 = temp2
        temp2 = parse_step(temp1, config["SLURM"]["Step"])

    mdate1 = datetime.strftime(temp1,"%Y%m%d%H")
    mdate2 = datetime.strftime(date2,"%Y%m%d%H")
    if mdate0 == mdate1:
        namelist["restartparam"]["ifrest"] = False
    else:
        namelist["restartparam"]["ifrest"] = True
    namelist["restartparam"]["mdate1"] = int(mdate1)
    namelist["restartparam"]["mdate2"] = int(mdate2)
    namelist["globdatparam"]["gdate1"] = int(mdate1)
    namelist["globdatparam"]["gdate2"] = int(mdate2)
    icbc_jobid = icbcrun(config,namelist,mdate1,mdate2,iodir,
            model_jobid if dynpft and model_jobid else icbc_jobid)
    model_jobid = regcmrun(config,namelist,mdate1,mdate2,iodir,
            icbc_jobid,model_jobid)
    post_jobid = postrun(config,namelist,mdate1,mdate2,iodir,
            model_jobid,post_jobid)

def icbcrun(c,n,d1,d2,io,jid):
    import string
    from simple_slurm import Slurm
    global static_done, dynpft, extension, only_model , no_preproc
    global submit
    if no_preproc:
        return 0
    if only_model or only_postproc:
        print("No preprocessing requested. Assuming ICBC ready.")
        return 0
    tempfile = os.path.join(io,"namelists",n["terrainparam"]["domname"]+
           "_namelist." + d1 + "." + d2 + ".in")
    n.write(tempfile,force = True)
    mail_type = "NONE"
    if c["SLURM"]["Mail"]:
        mail_type = "ALL"
    partition = c["SLURM"]["ICBCPartition"]
    job_name = n["terrainparam"]["domname"] + "_ICBC"
    account = c["SLURM"]["Account"]
    ntasks_per_node = c["SLURM"]["ICBCNtasks"]
    time = timedelta(hours = c["SLURM"]["Time"])
    mail_user = c["SLURM"]["Email"]
    nodes = c["SLURM"]["ICBCNodes"]
    output = os.path.join(io,"logs",f"{Slurm.JOB_NAME}_{Slurm.JOB_ID}.out")
    error = os.path.join(io,"logs",f"{Slurm.JOB_NAME}_{Slurm.JOB_ID}.err")
    if jid > 0:
        slurm = Slurm(
                partition = partition, job_name = job_name,
                account = account, ntasks_per_node = ntasks_per_node,
                time = time, mail_type = mail_type, mail_user = mail_user,
                output = output, error = error,
                nodes = nodes, dependency = dict(afterok = jid))
    else:
        slurm = Slurm(
                partition = partition, job_name = job_name,
                account = account, ntasks_per_node = ntasks_per_node,
                time = time, mail_type = mail_type, mail_user = mail_user,
                output = output, error = error, nodes = nodes)
    if "Extra" in c["SLURM"]:
        for item in c["SLURM"]["Extra"].split(','):
            slurm.add_cmd("#SBATCH "+item)
    slurm.add_cmd("module purge")
    slurm.add_cmd("source " + c["RegCM_Env"])
    slurm.add_cmd("export OMP_NUM_THREADS=" + str(c["SLURM"]["ICBCOMP"]))
    slurm.add_cmd("set -e")
    if not static_done:
        thebin = "terrain" + extension
        slurm.add_cmd(os.path.join(c["RegCM_Path"], thebin) + " " + tempfile)
    if "CLM45" in extension:
        if (not static_done) or dynpft:
            thebin = "mksurfdata" + extension
            slurm.add_cmd(os.path.join(c["RegCM_Path"],thebin) + " " + tempfile)
    thebin = "sst" + extension
    slurm.add_cmd(os.path.join(c["RegCM_Path"], thebin) + " " + tempfile)
    thebin = "icbc" + extension
    static_done = True
    return launch(slurm,os.path.join(c["RegCM_Path"], thebin) + " " + tempfile,
            io,"ICBC",d1,d2)

def regcmrun(c,n,d1,d2,io,jid,mjid):
    import string
    from simple_slurm import Slurm
    global extension, only_preproc, only_postproc
    global submit
    if only_preproc or only_postproc:
        print("No RegCM model run, assuming model output ready.")
        return 0
    tempfile = os.path.join(io,"namelists",n["terrainparam"]["domname"]+
           "_namelist." + d1 + "." + d2 + ".in")
    n.write(tempfile,force = True)
    mail_type = "NONE"
    if c["SLURM"]["Mail"]:
        mail_type = "ALL"
    partition = c["SLURM"]["ModelPartition"]
    job_name = n["terrainparam"]["domname"] + "_MODEL"
    account = c["SLURM"]["Account"]
    ntasks_per_node = c["SLURM"]["ModelNtasks"]
    time = timedelta(hours = c["SLURM"]["Time"])
    mail_user = c["SLURM"]["Email"]
    nodes = c["SLURM"]["ModelNodes"]
    output = os.path.join(io,"logs",f"{Slurm.JOB_NAME}_{Slurm.JOB_ID}.out")
    error = os.path.join(io,"logs",f"{Slurm.JOB_NAME}_{Slurm.JOB_ID}.err")
    if mjid > 0:
        if jid > 0:
            slurm = Slurm(
                partition = partition, job_name = job_name,
                account = account, ntasks_per_node = ntasks_per_node,
                time = time, mail_type = mail_type, mail_user = mail_user,
                output = output, error = error,
                nodes = nodes,
                dependency = dict(afterok = str(mjid) + ":" + str(jid)))
        else:
            slurm = Slurm(
                partition = partition, job_name = job_name,
                account = account, ntasks_per_node = ntasks_per_node,
                time = time, mail_type = mail_type, mail_user = mail_user,
                output = output, error = error,
                nodes = nodes, dependency = dict(afterok = mjid))
    else:
        if jid > 0:
            slurm = Slurm(
                partition = partition, job_name = job_name,
                account = account, ntasks_per_node = ntasks_per_node,
                time = time, mail_type = mail_type, mail_user = mail_user,
                output = output, error = error,
                nodes = nodes, dependency = dict(afterok = jid))
        else:
            slurm = Slurm(
                partition = partition, job_name = job_name,
                account = account, ntasks_per_node = ntasks_per_node,
                time = time, mail_type = mail_type, mail_user = mail_user,
                output = output, error = error, nodes = nodes)
    slurm.add_arguments(**c["ModelOptions"])
    if "Extra" in c["SLURM"]:
        for item in c["SLURM"]["Extra"].split(','):
            slurm.add_cmd("#SBATCH "+item)
    slurm.add_cmd("module purge")
    slurm.add_cmd("source " + c["RegCM_Env"])
    slurm.add_cmd("export OMP_NUM_THREADS=" + str(c["SLURM"]["ModelOMP"]))
    modelbin = ("regcm" + "MPI" + extension)
    binary = os.path.join(c["RegCM_Path"], modelbin)
    mode = io_mode(c)
    outdir = n["outparam"]["dirout"]
    slurm.add_cmd("source " + os.path.join(scripts,"job_setup.sh"))
    slurm.add_cmd("check_node")
    slurm.add_cmd("check_network")
    slurm.add_cmd("check_stack " + (mode or "namelist") + " " + binary +
            " || exit 1")
    if mode == "parallel":
        for key, name in (("StripeSize","STRIPE_SIZE"),
                ("StripePool","STRIPE_POOL"),("Aggregators","AGGREGATORS")):
            if c["IO"].get(key):
                slurm.add_cmd(name + "=" + str(c["IO"][key]))
        slurm.add_cmd("check_filesystem " + outdir + " || exit 1")
        slurm.add_cmd("stripe_dir " + outdir)
        slurm.add_cmd("set_io_hints " + os.path.join(io,"jobs"))
    elif mode == "async":
        slurm.add_cmd("export RCM_ASYNC_OUTPUT_GB=" +
                str(c["IO"].get("AsyncMemoryGB",16)))
    slurm.add_cmd("set_binding")
    slurm.add_cmd('mpirun "${MPIRUN_ARGS[@]}" $RANK_WRAPPER ' + binary + " " +
            tempfile)
    slurm.add_cmd("status=$?")
    if mode == "parallel":
        slurm.add_cmd("report_layout " + outdir)
    return launch(slurm,"exit $status",io,"MODEL",d1,d2)

def postrun(c,n,d1,d2,io,mjid,jid):
    import string
    import glob
    from simple_slurm import Slurm
    global extension, only_preproc, only_model , keep_files
    global no_postrpc
    global submit
    if no_postproc:
        return 0
    if only_preproc or only_model:
        print("No postprocessing requested. Assuming products ready.")
        return 0
    mail_type = "NONE"
    if c["SLURM"]["Mail"]:
        mail_type = "ALL"
    partition = c["SLURM"]["PostPartition"]
    job_name = n["terrainparam"]["domname"] + "_POST"
    account = c["SLURM"]["Account"]
    ntasks_per_node = c["SLURM"]["PostNtasks"]
    time = timedelta(hours = c["SLURM"]["Time"])
    mail_user = c["SLURM"]["Email"]
    nodes = c["SLURM"]["PostNodes"]
    output = os.path.join(io,"logs",f"{Slurm.JOB_NAME}_{Slurm.JOB_ID}.out")
    error = os.path.join(io,"logs",f"{Slurm.JOB_NAME}_{Slurm.JOB_ID}.err")
    if mjid > 0:
        if jid > 0:
            slurm = Slurm(
                partition = partition, job_name = job_name,
                account = account, ntasks_per_node = ntasks_per_node,
                time = time, mail_type = mail_type, mail_user = mail_user,
                output = output, error = error,
                nodes = nodes, dependency = dict(afterok = mjid, after = jid))
        else:
            slurm = Slurm(
                partition = partition, job_name = job_name,
                account = account, ntasks_per_node = ntasks_per_node,
                time = time, mail_type = mail_type, mail_user = mail_user,
                output = output, error = error,
                nodes = nodes, dependency = dict(afterok = mjid))
    else:
        if jid > 0:
            slurm = Slurm(
                partition = partition, job_name = job_name,
                account = account, ntasks_per_node = ntasks_per_node,
                time = time, mail_type = mail_type, mail_user = mail_user,
                output = output, error = error,
                nodes = nodes, dependency = dict(afterok = jid))
        else:
            slurm = Slurm(
                partition = partition, job_name = job_name,
                account = account, ntasks_per_node = ntasks_per_node,
                time = time, mail_type = mail_type, mail_user = mail_user,
                output = output, error = error, nodes = nodes)
    if "Extra" in c["SLURM"]:
        for item in c["SLURM"]["Extra"].split(','):
            slurm.add_cmd("#SBATCH "+item)
    slurm.add_cmd("module purge")
    slurm.add_cmd("source " + c["Pycordex_Env"])
    slurm.add_cmd("export OMP_NUM_THREADS=" + str(c["SLURM"]["PostOMP"]))
    opath = n["outparam"]["dirout"]
    domain = n["terrainparam"]["domname"]
    gcmdata = n["globdatparam"]["dattyp"].strip( )
    postpath = os.path.join(io,gcmdata,domain,"postproc")
    command = (os.path.join(c["Pycordex_Path"],"pycordexer.py") + 
           " -m \"" + c["CORDEX"]["email"] + "\"" +
           " -d " + c["CORDEX"]["domain"] +
           " -g " + c["CORDEX"]["global"] + 
           " -e " + c["CORDEX"]["experiment"] +
           " -b " + c["CORDEX"]["ensemble"] + 
           " -n " + c["CORDEX"]["notes"] +
           " -o " + postpath +
           " -p " + repr(ntasks_per_node) +
           " -r " + repr(c["CORDEX"]["regcm_release"]) +
           " --regcm-version-id " + repr(c["CORDEX"]["regcm_version_id"]))
    fbase = os.path.join(opath,n["terrainparam"]["domname"])
    dd1 = output_dates(n["outparam"]["outnwf"],
            datetime.strptime(d1,"%Y%m%d%H"),datetime.strptime(d2,"%Y%m%d%H"))
    atmfiles = list(fbase+"_ATM."+x+'.nc' for x in dd1)
    radfiles = list(fbase+"_RAD."+x+'.nc' for x in dd1)
    srffiles = list(fbase+"_SRF."+x+'.nc' for x in dd1)
    stsfiles = list(fbase+"_STS."+x+'.nc' for x in dd1)
    slurm.add_cmd("set -e")
    slurm.add_cmd("{")
    # Produce cordex variables
    for files, key in ((srffiles,"core_srfvars"),(stsfiles,"core_stsvars"),
            (srffiles,"tier1_srfvars"),(radfiles,"tier1_radvars"),
            (stsfiles,"tier1_stsvars"),(atmfiles,"tier1_atmvars"),
            (srffiles,"tier2_srfvars"),(radfiles,"tier2_radvars"),
            (stsfiles,"tier2_stsvars")):
        if c["CORDEX"][key]:
            for ff in files:
                slurm.add_cmd(command + " " + ff + " " + c["CORDEX"][key])
    slurm.add_cmd("}")
    if not keep_files:
        slurm.add_cmd("rm -f "+(" ".join(str(x) for x in srffiles)))
        slurm.add_cmd("rm -f "+(" ".join(str(x) for x in atmfiles)))
        slurm.add_cmd("rm -f "+(" ".join(str(x) for x in radfiles)))
        slurm.add_cmd("rm -f "+(" ".join(str(x) for x in stsfiles)))
    return launch(slurm,"echo Done.",io,"POST",d1,d2)

if __name__ == "__main__":
    runner(args)
