# C99 Code Generation, Shared Library Compilation, FMI 2.0 Co-Simulation FMU Export & HIL Runner (M8)

using Libdl

const _FMU_STATE_NAMES = (
    "pos_N", "pos_E", "pos_D",
    "vel_u", "vel_v", "vel_w",
    "quat_w", "quat_x", "quat_y", "quat_z",
    "omega_p", "omega_q", "omega_r",
)
const _FMU_INPUT_NAMES = ("aileron", "elevator", "rudder", "throttle")

function _c_double(x::Real)
    v = Float64(x)
    isnan(v) && throw(ArgumentError("Cannot emit NaN in generated C99 code"))
    return isfinite(v) ? repr(v) : (v > 0 ? "1e300" : "-1e300")
end

function _validate_c_model_name(model_name::AbstractString)
    occursin(r"^[A-Za-z_][A-Za-z0-9_]*$", model_name) ||
        throw(ArgumentError("model_name must be a valid C identifier matching ^[A-Za-z_][A-Za-z0-9_]*\$, got $(repr(model_name))"))
    return String(model_name)
end

function _c_export_macro()
    return """
    #if defined(_WIN32) || defined(__CYGWIN__)
    #  define ASL_FMI_EXPORT __declspec(dllexport)
    #elif defined(__GNUC__) && __GNUC__ >= 4
    #  define ASL_FMI_EXPORT __attribute__((visibility("default")))
    #else
    #  define ASL_FMI_EXPORT
    #endif
    """
end

function _fmi2_common_and_me_c_abi()
    return """
    /* ---------------- FMI 2.0 Co-Simulation & Model Exchange ABI ---------------- */
    typedef struct {
        double x[13];
        double u[4];
        double t;
    } AslFmiInstance;

    typedef struct {
        int newDiscreteStatesNeeded;
        int terminateSimulation;
        int nominalsOfContinuousStatesChanged;
        int valuesOfContinuousStatesChanged;
        int nextEventTimeDefined;
        double nextEventTime;
    } AslFmi2EventInfo;

    ASL_FMI_EXPORT const char* fmi2GetTypesPlatform(void) { return "default"; }
    ASL_FMI_EXPORT const char* fmi2GetVersion(void)       { return "2.0"; }

    ASL_FMI_EXPORT int fmi2SetDebugLogging(void* c, int loggingOn, size_t nCategories, const char* const categories[]) {
        (void)loggingOn; (void)nCategories; (void)categories;
        return c ? 0 : 3;
    }

    ASL_FMI_EXPORT void* fmi2Instantiate(const char* instanceName, int fmuType, const char* guid,
                                         const char* resourceLocation, const void* functions,
                                         int visible, int loggingOn) {
        (void)resourceLocation; (void)functions; (void)visible; (void)loggingOn;
        if (!instanceName || instanceName[0] == '\\0') return NULL;
        if (!guid || strcmp(guid, "{5ea8bca2-edad-4336-ae77-bcec83cb870f}") != 0) return NULL;
        if (fmuType != 0 && fmuType != 1) return NULL;
        AslFmiInstance* inst = (AslFmiInstance*)calloc(1, sizeof(AslFmiInstance));
        if (inst) { inst->x[6] = 1.0; }
        return inst;
    }

    ASL_FMI_EXPORT int fmi2SetupExperiment(void* c, int tolDef, double tol, double tStart, int stopDef, double tStop) {
        (void)tolDef; (void)tol; (void)stopDef; (void)tStop;
        AslFmiInstance* inst = (AslFmiInstance*)c;
        if (!inst) return 3;
        inst->t = tStart;
        return 0;
    }

    ASL_FMI_EXPORT int fmi2EnterInitializationMode(void* c) { return c ? 0 : 3; }
    ASL_FMI_EXPORT int fmi2ExitInitializationMode(void* c)  { return c ? 0 : 3; }
    ASL_FMI_EXPORT int fmi2Terminate(void* c)               { return c ? 0 : 3; }

    ASL_FMI_EXPORT int fmi2Reset(void* c) {
        AslFmiInstance* inst = (AslFmiInstance*)c;
        if (!inst) return 3;
        memset(inst, 0, sizeof(AslFmiInstance));
        inst->x[6] = 1.0;
        return 0;
    }

    ASL_FMI_EXPORT void fmi2FreeInstance(void* c) { free(c); }

    ASL_FMI_EXPORT int fmi2SetReal(void* c, const unsigned int vr[], size_t nvr, const double value[]) {
        AslFmiInstance* inst = (AslFmiInstance*)c;
        if (!inst) return 3;
        if (nvr > 0 && (!vr || !value)) return 3;
        for (size_t i = 0; i < nvr; ++i) {
            unsigned int v = vr[i];
            if (v < 13) inst->x[v] = value[i];
            else if (v < 17) inst->u[v - 13] = value[i];
            else return 3;
        }
        return 0;
    }

    ASL_FMI_EXPORT int fmi2GetReal(void* c, const unsigned int vr[], size_t nvr, double value[]) {
        AslFmiInstance* inst = (AslFmiInstance*)c;
        if (!inst) return 3;
        if (nvr > 0 && (!vr || !value)) return 3;
        int dx_computed = 0;
        double dx[13];
        for (size_t i = 0; i < nvr; ++i) {
            unsigned int v = vr[i];
            if (v < 13) {
                value[i] = inst->x[v];
            } else if (v < 17) {
                value[i] = inst->u[v - 13];
            } else if (v < 30) {
                if (!dx_computed) {
                    asl_aircraft_rhs(inst->x, inst->u, inst->t, dx);
                    dx_computed = 1;
                }
                value[i] = dx[v - 17];
            } else {
                return 3;
            }
        }
        return 0;
    }

    ASL_FMI_EXPORT int fmi2GetInteger(void* c, const unsigned int vr[], size_t nvr, int value[]) {
        (void)vr; (void)value;
        return (c && nvr == 0) ? 0 : 3;
    }
    ASL_FMI_EXPORT int fmi2SetInteger(void* c, const unsigned int vr[], size_t nvr, const int value[]) {
        (void)vr; (void)value;
        return (c && nvr == 0) ? 0 : 3;
    }
    ASL_FMI_EXPORT int fmi2GetBoolean(void* c, const unsigned int vr[], size_t nvr, int value[]) {
        (void)vr; (void)value;
        return (c && nvr == 0) ? 0 : 3;
    }
    ASL_FMI_EXPORT int fmi2SetBoolean(void* c, const unsigned int vr[], size_t nvr, const int value[]) {
        (void)vr; (void)value;
        return (c && nvr == 0) ? 0 : 3;
    }
    ASL_FMI_EXPORT int fmi2GetString(void* c, const unsigned int vr[], size_t nvr, const char* value[]) {
        (void)vr; (void)value;
        return (c && nvr == 0) ? 0 : 3;
    }
    ASL_FMI_EXPORT int fmi2SetString(void* c, const unsigned int vr[], size_t nvr, const char* const value[]) {
        (void)vr; (void)value;
        return (c && nvr == 0) ? 0 : 3;
    }

    ASL_FMI_EXPORT int fmi2SetRealInputDerivatives(void* c, const unsigned int vr[], size_t nvr, const int order[], const double value[]) {
        (void)vr; (void)order; (void)value;
        return (c && nvr == 0) ? 0 : 3;
    }
    ASL_FMI_EXPORT int fmi2GetRealOutputDerivatives(void* c, const unsigned int vr[], size_t nvr, const int order[], double value[]) {
        (void)vr; (void)order; (void)value;
        return (c && nvr == 0) ? 0 : 3;
    }

    ASL_FMI_EXPORT int fmi2DoStep(void* c, double currentCommunicationPoint, double communicationStepSize, int noSetFMUStatePrior) {
        (void)noSetFMUStatePrior;
        AslFmiInstance* inst = (AslFmiInstance*)c;
        if (!inst || !isfinite(currentCommunicationPoint) || !isfinite(communicationStepSize) || communicationStepSize < 0.0) return 3;
        if (communicationStepSize == 0.0) {
            inst->t = currentCommunicationPoint;
            return 0;
        }
        double nsub_d = ceil(communicationStepSize / 0.01);
        if (!isfinite(nsub_d) || nsub_d > 1.0e7) return 3;
        int nsub = (int)nsub_d;
        if (nsub < 1) nsub = 1;
        double h = communicationStepSize / (double)nsub;
        double t_cur = currentCommunicationPoint;
        for (int s = 0; s < nsub; ++s) {
            asl_aircraft_step_rk4(inst->x, inst->u, t_cur, h);
            double qn = sqrt(inst->x[6]*inst->x[6] + inst->x[7]*inst->x[7] + inst->x[8]*inst->x[8] + inst->x[9]*inst->x[9]);
            if (qn > 1e-12) {
                double inv_q = 1.0 / qn;
                inst->x[6] *= inv_q; inst->x[7] *= inv_q; inst->x[8] *= inv_q; inst->x[9] *= inv_q;
            } else {
                inst->x[6] = 1.0; inst->x[7] = 0.0; inst->x[8] = 0.0; inst->x[9] = 0.0;
            }
            t_cur += h;
        }
        inst->t = currentCommunicationPoint + communicationStepSize;
        return 0;
    }

    ASL_FMI_EXPORT int fmi2CancelStep(void* c) { return c ? 0 : 3; }

    ASL_FMI_EXPORT int fmi2GetStatus(void* c, int s, int* value) {
        (void)s;
        if (!c || !value) return 3;
        *value = 0;
        return 0;
    }
    ASL_FMI_EXPORT int fmi2GetRealStatus(void* c, int s, double* value) {
        (void)s;
        AslFmiInstance* inst = (AslFmiInstance*)c;
        if (!inst || !value) return 3;
        *value = inst->t;
        return 0;
    }
    ASL_FMI_EXPORT int fmi2GetIntegerStatus(void* c, int s, int* value) {
        (void)s;
        if (!c || !value) return 3;
        *value = 0;
        return 0;
    }
    ASL_FMI_EXPORT int fmi2GetBooleanStatus(void* c, int s, int* value) {
        (void)s;
        if (!c || !value) return 3;
        *value = 0;
        return 0;
    }
    ASL_FMI_EXPORT int fmi2GetStringStatus(void* c, int s, const char** value) {
        (void)s;
        if (!c || !value) return 3;
        *value = "";
        return 0;
    }

    /* ---------------- FMI 2.0 Model Exchange (ME) ABI ---------------- */
    ASL_FMI_EXPORT int fmi2EnterEventMode(void* c) { return c ? 0 : 3; }

    ASL_FMI_EXPORT int fmi2NewDiscreteStates(void* c, void* eventInfo) {
        if (!c || !eventInfo) return 3;
        AslFmi2EventInfo* ei = (AslFmi2EventInfo*)eventInfo;
        ei->newDiscreteStatesNeeded = 0;
        ei->terminateSimulation = 0;
        ei->nominalsOfContinuousStatesChanged = 0;
        ei->valuesOfContinuousStatesChanged = 0;
        ei->nextEventTimeDefined = 0;
        ei->nextEventTime = 0.0;
        return 0;
    }

    ASL_FMI_EXPORT int fmi2EnterContinuousTimeMode(void* c) { return c ? 0 : 3; }

    ASL_FMI_EXPORT int fmi2SetTime(void* c, double time) {
        AslFmiInstance* inst = (AslFmiInstance*)c;
        if (!inst) return 3;
        inst->t = time;
        return 0;
    }

    ASL_FMI_EXPORT int fmi2SetContinuousStates(void* c, const double x[], size_t nx) {
        AslFmiInstance* inst = (AslFmiInstance*)c;
        if (!inst || !x || nx != 13) return 3;
        memcpy(inst->x, x, 13 * sizeof(double));
        return 0;
    }

    ASL_FMI_EXPORT int fmi2GetContinuousStates(void* c, double x[], size_t nx) {
        AslFmiInstance* inst = (AslFmiInstance*)c;
        if (!inst || !x || nx != 13) return 3;
        memcpy(x, inst->x, 13 * sizeof(double));
        return 0;
    }

    ASL_FMI_EXPORT int fmi2GetNominalsOfContinuousStates(void* c, double x_nominal[], size_t nx) {
        if (!c || !x_nominal || nx != 13) return 3;
        for (size_t i = 0; i < 13; ++i) x_nominal[i] = 1.0;
        return 0;
    }

    ASL_FMI_EXPORT int fmi2GetDerivatives(void* c, double derivatives[], size_t nx) {
        AslFmiInstance* inst = (AslFmiInstance*)c;
        if (!inst || !derivatives || nx != 13) return 3;
        asl_aircraft_rhs(inst->x, inst->u, inst->t, derivatives);
        return 0;
    }

    ASL_FMI_EXPORT int fmi2GetEventIndicators(void* c, double eventIndicators[], size_t ni) {
        (void)eventIndicators;
        if (!c || ni != 0) return 3;
        return 0;
    }

    ASL_FMI_EXPORT int fmi2CompletedIntegratorStep(void* c, int noSetFMUStatePrior, int* enterEventMode, int* terminateSimulation) {
        (void)noSetFMUStatePrior;
        if (!c) return 3;
        if (enterEventMode) *enterEventMode = 0;
        if (terminateSimulation) *terminateSimulation = 0;
        return 0;
    }

    /* Remaining mandatory FMI 2.0 ABI symbols (unsupported optional features return fmi2Error = 3) */
    ASL_FMI_EXPORT int fmi2GetFMUstate(void* c, void** FMUstate) {
        (void)c; (void)FMUstate;
        return 3;
    }
    ASL_FMI_EXPORT int fmi2SetFMUstate(void* c, void* FMUstate) {
        (void)c; (void)FMUstate;
        return 3;
    }
    ASL_FMI_EXPORT int fmi2FreeFMUstate(void* c, void** FMUstate) {
        (void)c; (void)FMUstate;
        return 3;
    }
    ASL_FMI_EXPORT int fmi2SerializedFMUstateSize(void* c, void* FMUstate, size_t* size) {
        (void)c; (void)FMUstate; (void)size;
        return 3;
    }
    ASL_FMI_EXPORT int fmi2SerializeFMUstate(void* c, void* FMUstate, char serializedState[], size_t size) {
        (void)c; (void)FMUstate; (void)serializedState; (void)size;
        return 3;
    }
    ASL_FMI_EXPORT int fmi2DeSerializeFMUstate(void* c, const char serializedState[], size_t size, void** FMUstate) {
        (void)c; (void)serializedState; (void)size; (void)FMUstate;
        return 3;
    }
    ASL_FMI_EXPORT int fmi2GetDirectionalDerivative(
        void* c, const unsigned int vUnknown_ref[], size_t nUnknown,
        const unsigned int vKnown_ref[], size_t nKnown,
        const double dvKnown[], double dvUnknown[]
    ) {
        (void)c; (void)vUnknown_ref; (void)nUnknown;
        (void)vKnown_ref; (void)nKnown; (void)dvKnown; (void)dvUnknown;
        return 3;
    }
    """
end

function _fmi2_model_description(model_name::AbstractString; fmi_type::Symbol=:both)
    _validate_c_model_name(model_name)
    fmi_type in (:cs, :me, :both) || throw(ArgumentError("fmi_type must be :cs, :me, or :both"))
    vars_xml = String[]
    for (idx, nm) in enumerate(_FMU_STATE_NAMES)
        vr = idx - 1
        start_val = (idx == 7) ? "1.0" : "0.0"
        push!(vars_xml, """    <ScalarVariable name="$(nm)" valueReference="$(vr)" causality="output" variability="continuous" initial="exact"><Real start="$(start_val)"/></ScalarVariable>""")
    end
    for (idx, nm) in enumerate(_FMU_INPUT_NAMES)
        vr = 12 + idx
        push!(vars_xml, """    <ScalarVariable name="$(nm)" valueReference="$(vr)" causality="input" variability="continuous"><Real start="0.0"/></ScalarVariable>""")
    end
    if fmi_type in (:me, :both)
        for (idx, nm) in enumerate(_FMU_STATE_NAMES)
            vr = 16 + idx
            push!(vars_xml, """    <ScalarVariable name="der($(nm))" valueReference="$(vr)" causality="local" variability="continuous" initial="calculated"><Real derivative="$(idx)"/></ScalarVariable>""")
        end
    end

    sections = String[]
    if fmi_type in (:me, :both)
        push!(sections, """  <ModelExchange
    modelIdentifier="$(model_name)"
    completedIntegratorStepNotNeeded="false"/>""")
    end
    if fmi_type in (:cs, :both)
        push!(sections, """  <CoSimulation
    modelIdentifier="$(model_name)"
    canHandleVariableCommunicationStepSize="true"/>""")
    end

    me_struct = if fmi_type in (:me, :both)
        """
            <Derivatives>
        $(join(["      <Unknown index=\"$(17 + i)\"/>" for i in 1:13], "\n"))
            </Derivatives>
            <InitialUnknowns>
        $(join(["      <Unknown index=\"$(17 + i)\"/>" for i in 1:13], "\n"))
            </InitialUnknowns>"""
    else
        ""
    end

    return """
    <?xml version="1.0" encoding="UTF-8"?>
    <fmiModelDescription
      fmiVersion="2.0"
      modelName="$(model_name)"
      guid="{5ea8bca2-edad-4336-ae77-bcec83cb870f}"
      generationTool="ASL.jl M8 Exporter"
      numberOfEventIndicators="0">
    $(join(sections, "\n"))
      <ModelVariables>
    $(join(vars_xml, "\n"))
      </ModelVariables>
      <ModelStructure>
        <Outputs>
    $(join(["      <Unknown index=\"$i\"/>" for i in 1:13], "\n"))
        </Outputs>$(isempty(me_struct) ? "" : "\n" * me_struct)
      </ModelStructure>
    </fmiModelDescription>
    """
end

"""
    export_c_model(model::AircraftModel{<:MassProperties,<:LinearAeroModel,<:SimpleJetEngine},
                   out_dir::AbstractString; model_name::AbstractString="asl_aircraft",
                   fmi_type::Symbol=:both)
        -> NamedTuple{(:header_path, :source_path, :xml_path)}

Generate standalone, zero-allocation C99 code (`<model_name>.h`, `<model_name>.c`) and
an FMI 2.0 (`:cs`, `:me`, or `:both`) `modelDescription.xml` embedding `model`'s exact mass,
inertia, aerodynamic stability/control derivatives, jet propulsion, US76 ISA atmosphere,
and 6-DOF rigid-body RK4 step + FMI 2.0 Co-Simulation & Model Exchange C ABI entrypoints.
"""
function export_c_model(
    model::AircraftModel{<:MassProperties,<:LinearAeroModel,<:SimpleJetEngine},
    out_dir::AbstractString;
    model_name::AbstractString="asl_aircraft",
    fmi_type::Symbol=:both,
)
    _validate_c_model_name(model_name)
    model.gear === nothing || throw(ArgumentError("C99/FMI codegen does not support landing gear models (model.gear must be nothing)"))
    mkpath(out_dir)
    h_path = joinpath(out_dir, "$(model_name).h")
    c_path = joinpath(out_dir, "$(model_name).c")
    xml_path = joinpath(out_dir, "modelDescription.xml")

    m = model.mass
    a = model.aero
    g = a.geom
    e = model.propulsion

    guard = uppercase(replace(model_name, r"[^A-Za-z0-9]" => "_")) * "_H"

    header_src = """
    #ifndef $(guard)
    #define $(guard)

    $(_c_export_macro())

    #ifdef __cplusplus
    extern "C" {
    #endif

    /* Pure 6-DOF RHS: x[13] = [N,E,D, u,v,w, qw,qx,qy,qz, p,q,r], u_ctrl[4] = [da,de,dr,dt] */
    ASL_FMI_EXPORT void asl_aircraft_rhs(const double x[13], const double u_ctrl[4], double t, double dx[13]);

    /* Fixed-step RK4 integration of 6-DOF aircraft over dt [s] */
    ASL_FMI_EXPORT void asl_aircraft_step_rk4(double x[13], const double u_ctrl[4], double t, double dt);

    #ifdef __cplusplus
    }
    #endif

    #endif /* $(guard) */
    """

    c_src = """
    #include "$(model_name).h"
    #include <math.h>
    #include <stdlib.h>
    #include <string.h>

    /* Embedded AircraftModel parameters (SI units) */
    static const double ASL_G0 = 9.80665;
    static const double ASL_R_AIR = 287.05287;
    static const double ASL_GAMMA_AIR = 1.4;
    static const double ASL_RHO0 = 1.225;

    static const double ASL_MASS = $(_c_double(m.mass));
    static const double ASL_CG[3] = {$(_c_double(m.cg[1])), $(_c_double(m.cg[2])), $(_c_double(m.cg[3]))};
    static const double ASL_J[9] = {
        $(_c_double(m.inertia[1,1])), $(_c_double(m.inertia[1,2])), $(_c_double(m.inertia[1,3])),
        $(_c_double(m.inertia[2,1])), $(_c_double(m.inertia[2,2])), $(_c_double(m.inertia[2,3])),
        $(_c_double(m.inertia[3,1])), $(_c_double(m.inertia[3,2])), $(_c_double(m.inertia[3,3]))
    };
    static const double ASL_JINV[9] = {
        $(_c_double(m.inv_inertia[1,1])), $(_c_double(m.inv_inertia[1,2])), $(_c_double(m.inv_inertia[1,3])),
        $(_c_double(m.inv_inertia[2,1])), $(_c_double(m.inv_inertia[2,2])), $(_c_double(m.inv_inertia[2,3])),
        $(_c_double(m.inv_inertia[3,1])), $(_c_double(m.inv_inertia[3,2])), $(_c_double(m.inv_inertia[3,3]))
    };

    static const double ASL_S = $(_c_double(g.S));
    static const double ASL_B = $(_c_double(g.b));
    static const double ASL_CBAR = $(_c_double(g.c_bar));
    static const double ASL_AERO_REF[3] = {$(_c_double(g.aero_ref[1])), $(_c_double(g.aero_ref[2])), $(_c_double(g.aero_ref[3]))};

    static const double ASL_CL0 = $(_c_double(a.CL0));
    static const double ASL_CLA = $(_c_double(a.CLa));
    static const double ASL_CLQ = $(_c_double(a.CLq));
    static const double ASL_CLDE = $(_c_double(a.CLde));
    static const double ASL_CD0 = $(_c_double(a.CD0));
    static const double ASL_KIND = $(_c_double(a.k_ind));
    static const double ASL_CYB = $(_c_double(a.CYb));
    static const double ASL_CYP = $(_c_double(a.CYp));
    static const double ASL_CYR = $(_c_double(a.CYr));
    static const double ASL_CYDA = $(_c_double(a.CYda));
    static const double ASL_CYDR = $(_c_double(a.CYdr));
    static const double ASL_CLB = $(_c_double(a.Clb));
    static const double ASL_CLP = $(_c_double(a.Clp));
    static const double ASL_CLR = $(_c_double(a.Clr));
    static const double ASL_CLDA = $(_c_double(a.Clda));
    static const double ASL_CLDR = $(_c_double(a.Cldr));
    static const double ASL_CM0 = $(_c_double(a.Cm0));
    static const double ASL_CMA = $(_c_double(a.Cma));
    static const double ASL_CMQ = $(_c_double(a.Cmq));
    static const double ASL_CMDE = $(_c_double(a.Cmde));
    static const double ASL_CNB = $(_c_double(a.Cnb));
    static const double ASL_CNP = $(_c_double(a.Cnp));
    static const double ASL_CNR = $(_c_double(a.Cnr));
    static const double ASL_CNDA = $(_c_double(a.Cnda));
    static const double ASL_CNDR = $(_c_double(a.Cndr));

    static const double ASL_TMAX = $(_c_double(e.T_max_sl));
    static const double ASL_NRHO = $(_c_double(e.n_rho));
    static const double ASL_KMACH = $(_c_double(e.k_mach));
    static const double ASL_ENG_POS[3] = {$(_c_double(e.position[1])), $(_c_double(e.position[2])), $(_c_double(e.position[3]))};
    static const double ASL_ENG_DIR[3] = {$(_c_double(e.direction[1])), $(_c_double(e.direction[2])), $(_c_double(e.direction[3]))};

    static inline double clamp_d(double x, double lo, double hi) {
        return x < lo ? lo : (x > hi ? hi : x);
    }

    static void isa_atmosphere_c(double alt, double *rho_out, double *a_out) {
        static const double h_base[7] = {0.0, 11000.0, 20000.0, 32000.0, 47000.0, 51000.0, 71000.0};
        static const double t_base[7] = {288.15, 216.65, 216.65, 228.65, 270.65, 270.65, 214.65};
        static const double p_base[7] = {101325.0, 22632.06397346291, 5474.8886696777745,
                                         868.0186847552279, 110.90630555496608, 66.93887311868734, 3.956420428040732};
        static const double lapse[7]  = {-0.0065, 0.0, 0.001, 0.0028, 0.0, -0.0028, -0.002};
        double z = clamp_d(alt, -5000.0, 86000.0);
        double h = 6356766.0 * z / (6356766.0 + z);
        int idx = 0;
        for (int i = 6; i >= 1; --i) {
            if (h >= h_base[i]) { idx = i; break; }
        }
        double dh = h - h_base[idx];
        double L = lapse[idx];
        double Tb = t_base[idx];
        double T = Tb + L * dh;
        double P = (L == 0.0) ? p_base[idx] * exp(-ASL_G0 * dh / (ASL_R_AIR * Tb))
                              : p_base[idx] * pow(T / Tb, -ASL_G0 / (ASL_R_AIR * L));
        if (T < 1.0) T = 1.0;
        *rho_out = P / (ASL_R_AIR * T);
        *a_out = sqrt(ASL_GAMMA_AIR * ASL_R_AIR * T);
    }

    void asl_aircraft_rhs(const double x[13], const double u_ctrl[4], double t, double dx[13]) {
        (void)t;
        if (!x || !u_ctrl || !dx) return;
        double u = x[3], v = x[4], w = x[5];
        double qw = x[6], qx = x[7], qy = x[8], qz = x[9];
        double p = x[10], q = x[11], r = x[12];
        double nrm = sqrt(qw*qw + qx*qx + qy*qy + qz*qz);
        double wq = 1.0, xq = 0.0, yq = 0.0, zq = 0.0;
        if (nrm > 1e-12) {
            double inv_n = 1.0 / nrm;
            wq = qw*inv_n; xq = qx*inv_n; yq = qy*inv_n; zq = qz*inv_n;
        }

        /* C_nb (body to NED) */
        double C00 = 1.0 - 2.0*(yq*yq + zq*zq), C01 = 2.0*(xq*yq - wq*zq),       C02 = 2.0*(xq*zq + wq*yq);
        double C10 = 2.0*(xq*yq + wq*zq),       C11 = 1.0 - 2.0*(xq*xq + zq*zq), C12 = 2.0*(yq*zq - wq*xq);
        double C20 = 2.0*(xq*zq - wq*yq),       C21 = 2.0*(yq*zq + wq*xq),       C22 = 1.0 - 2.0*(xq*xq + yq*yq);

        double alt = -x[2];
        double rho = 1.225, a_snd = 340.294;
        isa_atmosphere_c(alt, &rho, &a_snd);

        double V = sqrt(u*u + v*v + w*w);
        double alpha = (V > 1e-12) ? atan2(w, u) : 0.0;
        double beta  = (V > 1e-12) ? asin(clamp_d(v / V, -1.0, 1.0)) : 0.0;
        double mach  = V / a_snd;
        double qbar  = 0.5 * rho * V * V;

        double inv_2V = (V > 1e-3) ? (0.5 / V) : 0.0;
        double ph = p * ASL_B * inv_2V;
        double qh = q * ASL_CBAR * inv_2V;
        double rh = r * ASL_B * inv_2V;

        double da = u_ctrl[0], de = u_ctrl[1], dr = u_ctrl[2], dt_cmd = clamp_d(u_ctrl[3], 0.0, 1.0);

        double CL = ASL_CL0 + ASL_CLA*alpha + ASL_CLQ*qh + ASL_CLDE*de;
        double ge_factor = 1.0;
        if (isfinite(alt) && alt < ASL_B) {
            double h_ratio = (alt > 0.0 ? alt : 0.0) / ASL_B;
            double t_ge = 16.0 * h_ratio;
            ge_factor = (t_ge * t_ge) / (1.0 + t_ge * t_ge);
        }
        double CD = ASL_CD0 + ge_factor * ASL_KIND * CL * CL;
        double CY = ASL_CYB*beta + ASL_CYP*ph + ASL_CYR*rh + ASL_CYDA*da + ASL_CYDR*dr;

        double Cl = ASL_CLB*beta + ASL_CLP*ph + ASL_CLR*rh + ASL_CLDA*da + ASL_CLDR*dr;
        double Cm = ASL_CM0 + ASL_CMA*alpha + ASL_CMQ*qh + ASL_CMDE*de;
        double Cn = ASL_CNB*beta + ASL_CNP*ph + ASL_CNR*rh + ASL_CNDA*da + ASL_CNDR*dr;

        double qS = qbar * ASL_S;
        double Fwx = -qS * CD, Fwy = qS * CY, Fwz = -qS * CL;
        double sa = sin(alpha), ca = cos(alpha);
        double sb = sin(beta),  cb = cos(beta);

        /* C_bw = transpose(C_wb) */
        double Fa_x = (ca*cb)*Fwx + (-ca*sb)*Fwy + (-sa)*Fwz;
        double Fa_y = (sb)*Fwx    + (cb)*Fwy;
        double Fa_z = (sa*cb)*Fwx + (-sa*sb)*Fwy + (ca)*Fwz;

        double ra_x = ASL_AERO_REF[0] - ASL_CG[0];
        double ra_y = ASL_AERO_REF[1] - ASL_CG[1];
        double ra_z = ASL_AERO_REF[2] - ASL_CG[2];
        double Ma_x = qS * ASL_B * Cl    + (ra_y*Fa_z - ra_z*Fa_y);
        double Ma_y = qS * ASL_CBAR * Cm + (ra_z*Fa_x - ra_x*Fa_z);
        double Ma_z = qS * ASL_B * Cn    + (ra_x*Fa_y - ra_y*Fa_x);

        double sigma = rho / ASL_RHO0;
        if (sigma < 0.0) sigma = 0.0;
        double mfac = 1.0 + ASL_KMACH * mach;
        if (mfac < 0.0) mfac = 0.0;
        double T_mag = dt_cmd * ASL_TMAX * pow(sigma, ASL_NRHO) * mfac;
        double Fp_x = T_mag * ASL_ENG_DIR[0];
        double Fp_y = T_mag * ASL_ENG_DIR[1];
        double Fp_z = T_mag * ASL_ENG_DIR[2];
        double rp_x = ASL_ENG_POS[0] - ASL_CG[0];
        double rp_y = ASL_ENG_POS[1] - ASL_CG[1];
        double rp_z = ASL_ENG_POS[2] - ASL_CG[2];
        double Mp_x = rp_y*Fp_z - rp_z*Fp_y;
        double Mp_y = rp_z*Fp_x - rp_x*Fp_z;
        double Mp_z = rp_x*Fp_y - rp_y*Fp_x;

        double Fx = Fa_x + Fp_x, Fy = Fa_y + Fp_y, Fz = Fa_z + Fp_z;
        double Mx = Ma_x + Mp_x, My = Ma_y + Mp_y, Mz = Ma_z + Mp_z;

        /* Position derivative */
        dx[0] = C00*u + C01*v + C02*w;
        dx[1] = C10*u + C11*v + C12*w;
        dx[2] = C20*u + C21*v + C22*w;

        /* Velocity derivative (C_bn * g_n = row 3 of C_nb * g0) */
        dx[3] = Fx / ASL_MASS + C20*ASL_G0 - (q*w - r*v);
        dx[4] = Fy / ASL_MASS + C21*ASL_G0 - (r*u - p*w);
        dx[5] = Fz / ASL_MASS + C22*ASL_G0 - (p*v - q*u);

        /* Quaternion derivative with Baumgarte stabilization */
        double qerr = 1.0 - (qw*qw + qx*qx + qy*qy + qz*qz);
        double corr = 10.0 * qerr;
        dx[6] = -0.5*(qx*p + qy*q + qz*r) + corr*qw;
        dx[7] =  0.5*(qw*p + qy*r - qz*q) + corr*qx;
        dx[8] =  0.5*(qw*q - qx*r + qz*p) + corr*qy;
        dx[9] =  0.5*(qw*r + qx*q - qy*p) + corr*qz;

        /* Angular velocity derivative */
        double Jw0 = ASL_J[0]*p + ASL_J[1]*q + ASL_J[2]*r;
        double Jw1 = ASL_J[3]*p + ASL_J[4]*q + ASL_J[5]*r;
        double Jw2 = ASL_J[6]*p + ASL_J[7]*q + ASL_J[8]*r;
        double tau0 = Mx - (q*Jw2 - r*Jw1);
        double tau1 = My - (r*Jw0 - p*Jw2);
        double tau2 = Mz - (p*Jw1 - q*Jw0);
        dx[10] = ASL_JINV[0]*tau0 + ASL_JINV[1]*tau1 + ASL_JINV[2]*tau2;
        dx[11] = ASL_JINV[3]*tau0 + ASL_JINV[4]*tau1 + ASL_JINV[5]*tau2;
        dx[12] = ASL_JINV[6]*tau0 + ASL_JINV[7]*tau1 + ASL_JINV[8]*tau2;
    }

    void asl_aircraft_step_rk4(double x[13], const double u_ctrl[4], double t, double dt) {
        if (!x || !u_ctrl) return;
        double k1[13], k2[13], k3[13], k4[13], tmp[13];
        asl_aircraft_rhs(x, u_ctrl, t, k1);
        for (int i = 0; i < 13; ++i) tmp[i] = x[i] + 0.5*dt*k1[i];
        asl_aircraft_rhs(tmp, u_ctrl, t + 0.5*dt, k2);
        for (int i = 0; i < 13; ++i) tmp[i] = x[i] + 0.5*dt*k2[i];
        asl_aircraft_rhs(tmp, u_ctrl, t + 0.5*dt, k3);
        for (int i = 0; i < 13; ++i) tmp[i] = x[i] + dt*k3[i];
        asl_aircraft_rhs(tmp, u_ctrl, t + dt, k4);
        for (int i = 0; i < 13; ++i) {
            x[i] += (dt / 6.0) * (k1[i] + 2.0*k2[i] + 2.0*k3[i] + k4[i]);
        }
    }

    $(_fmi2_common_and_me_c_abi())
    """

    xml_src = _fmi2_model_description(model_name; fmi_type=fmi_type)

    write(h_path, header_src)
    write(c_path, c_src)
    write(xml_path, xml_src)
    return (header_path=h_path, source_path=c_path, xml_path=xml_path)
end

function _find_c_compiler(preferred::AbstractString="gcc")
    for cand in (preferred, "gcc", "clang", "cc")
        if Sys.which(cand) !== nothing
            return cand
        end
    end
    return nothing
end

"""
    compile_shared_lib(c_path::AbstractString, so_path::AbstractString; compiler="gcc") -> String

Compile generated C99 model source into a native shared library (`.so` / `.dylib` / `.dll`).
"""
function compile_shared_lib(c_path::AbstractString, so_path::AbstractString; compiler::AbstractString="gcc")
    comp = _find_c_compiler(compiler)
    comp === nothing && error("No C compiler found in PATH (tried `$compiler`, `gcc`, `clang`, `cc`)")
    abs_c = abspath(c_path)
    abs_so = abspath(so_path)
    mkpath(dirname(abs_so))
    if Sys.iswindows()
        run(`$comp -O3 -shared -std=c99 $abs_c -lm -o $abs_so`)
    else
        run(`$comp -O3 -shared -fPIC -std=c99 $abs_c -lm -o $abs_so`)
    end
    return abs_so
end

function _fmi_platform_dir()
    if Sys.islinux()
        return Sys.WORD_SIZE == 64 ? "linux64" : "linux32"
    elseif Sys.isapple()
        return Sys.WORD_SIZE == 64 ? "darwin64" : "darwin32"
    elseif Sys.iswindows()
        return Sys.WORD_SIZE == 64 ? "win64" : "win32"
    end
    return Sys.WORD_SIZE == 64 ? "linux64" : "linux32"
end

"""
    export_fmu(model::AircraftModel, fmu_path::AbstractString;
               model_name="asl_aircraft", compile_binary=true, compiler="gcc",
               fmi_type::Symbol=:both, keep_staging::Bool=false)
        -> NamedTuple{(:fmu_path, :staging_dir, :has_binary, :so_path)}

Package `model` as an FMI 2.0 (`:cs`, `:me`, or `:both`) `.fmu` archive (including
`modelDescription.xml`, C99 `sources/`, and optionally compiled native
`binaries/<platform>/<model_name>.{so,dylib,dll}`).
Defaults to `keep_staging=false` (automatically removes the temporary staging directory after packaging
and returns `staging_dir=nothing, so_path=nothing`). Set `keep_staging=true` to retain `staging_dir`
and `so_path` for inspection or `run_hil_benchmark`; the caller is then responsible for removing `staging_dir`.
"""
function export_fmu(
    model::AircraftModel,
    fmu_path::AbstractString;
    model_name::AbstractString="asl_aircraft",
    compile_binary::Bool=true,
    compiler::AbstractString="gcc",
    fmi_type::Symbol=:both,
    keep_staging::Bool=false,
)
    _validate_c_model_name(model_name)
    stage_dir = mktempdir()
    try
        src_dir = joinpath(stage_dir, "sources")
        res = export_c_model(model, src_dir; model_name=model_name, fmi_type=fmi_type)
        cp(res.xml_path, joinpath(stage_dir, "modelDescription.xml"); force=true)
        rm(res.xml_path)

        so_path = nothing
        has_bin = false
        comp = compile_binary ? _find_c_compiler(compiler) : nothing
        if comp !== nothing
            plat = _fmi_platform_dir()
            ext = Sys.isapple() ? "dylib" : (Sys.iswindows() ? "dll" : "so")
            bin_dir = joinpath(stage_dir, "binaries", plat)
            so_path = compile_shared_lib(res.source_path, joinpath(bin_dir, "$(model_name).$(ext)"); compiler=comp)
            has_bin = true
        end

        abs_fmu = abspath(fmu_path)
        mkpath(dirname(abs_fmu))
        rm(abs_fmu; force=true)
        if Sys.which("zip") !== nothing
            run(pipeline(Cmd(`zip -q -r $abs_fmu .`; dir=stage_dir); stdout=devnull, stderr=devnull))
        elseif Sys.iswindows() && (Sys.which("pwsh") !== nothing || Sys.which("powershell") !== nothing)
            ps = Sys.which("pwsh") !== nothing ? "pwsh" : "powershell"
            tmp_zip = abs_fmu * ".zip"
            rm(tmp_zip; force=true)
            ps_zip = replace(tmp_zip, "'" => "''")
            ps_cmd = "Compress-Archive -Path '*' -DestinationPath '$(ps_zip)' -Force"
            run(pipeline(Cmd(`$ps -NoProfile -NonInteractive -Command $ps_cmd`; dir=stage_dir); stdout=devnull, stderr=devnull))
            mv(tmp_zip, abs_fmu; force=true)
        elseif Sys.which("7z") !== nothing || Sys.which("7za") !== nothing
            sz = Sys.which("7z") !== nothing ? "7z" : "7za"
            run(pipeline(Cmd(`$sz a -tzip -bso0 -bsp0 $abs_fmu .`; dir=stage_dir); stdout=devnull, stderr=devnull))
        else
            error("No ZIP archiver found in PATH (tried `zip`, PowerShell `Compress-Archive`, `7z`); cannot package FMU archive at $abs_fmu")
        end

        if !keep_staging
            rm(stage_dir; recursive=true, force=true)
            return (fmu_path=abs_fmu, staging_dir=nothing, has_binary=has_bin, so_path=nothing)
        end
        return (fmu_path=abs_fmu, staging_dir=stage_dir, has_binary=has_bin, so_path=so_path)
    catch
        rm(stage_dir; recursive=true, force=true)
        rethrow()
    end
end

"""
    HILBenchmarkResult

Real-time Hardware-in-the-Loop (HIL) execution timing statistics for a compiled C shared library:
- `steps`: total real-time ticks executed
- `dt_s`: target fixed step size [s]
- `mean_step_us`, `max_step_us`, `p99_step_us`: measured per-step wall-clock latency [μs]
- `overruns`: count of steps exceeding `dt_s`
- `final_state`: final 13-element aircraft state
"""
struct HILBenchmarkResult
    steps::Int
    dt_s::Float64
    mean_step_us::Float64
    max_step_us::Float64
    p99_step_us::Float64
    overruns::Int
    final_state::Vector{Float64}
end

"""
    run_hil_benchmark(so_path::AbstractString, x0::AbstractVector, u_ctrl::AbstractVector;
                      dt::Real=0.005, steps::Int=1000) -> HILBenchmarkResult

Load a compiled `asl_aircraft` shared library via `Libdl`, run `steps` deterministic
fixed-step RK4 HIL ticks (`asl_aircraft_step_rk4`), and measure step latency & deadline overruns.
"""
function run_hil_benchmark(
    so_path::AbstractString,
    x0::AbstractVector{<:Real},
    u_ctrl::AbstractVector{<:Real};
    dt::Real=0.005,
    steps::Int=1000,
)
    length(x0) == 13 || throw(DimensionMismatch("x0 must have length 13"))
    length(u_ctrl) == 4 || throw(DimensionMismatch("u_ctrl must have length 4"))
    steps >= 1 || throw(ArgumentError("steps must be >= 1"))
    dt > 0 || throw(ArgumentError("dt must be positive, got $dt"))

    x = Float64.(x0)
    u = Float64.(u_ctrl)
    dt_f = Float64(dt)
    dt_ns = dt_f * 1e9
    lat_us = Vector{Float64}(undef, steps)
    overruns = 0

    handle = Libdl.dlopen(so_path)
    try
        step_ptr = Libdl.dlsym(handle, :asl_aircraft_step_rk4)
        # Warmup
        ccall(step_ptr, Cvoid, (Ptr{Cdouble}, Ptr{Cdouble}, Cdouble, Cdouble), x, u, 0.0, dt_f)
        copyto!(x, Float64.(x0))

        t = 0.0
        for k in 1:steps
            t0_ns = time_ns()
            ccall(step_ptr, Cvoid, (Ptr{Cdouble}, Ptr{Cdouble}, Cdouble, Cdouble), x, u, t, dt_f)
            elapsed_ns = Float64(time_ns() - t0_ns)
            lat_us[k] = elapsed_ns / 1000.0
            if elapsed_ns > dt_ns
                overruns += 1
            end
            t += dt_f
        end
    finally
        Libdl.dlclose(handle)
    end

    sort!(lat_us)
    p99_idx = clamp(ceil(Int, 0.99 * steps), 1, steps)
    return HILBenchmarkResult(
        steps, dt_f,
        sum(lat_us) / steps,
        lat_us[end],
        lat_us[p99_idx],
        overruns,
        x,
    )
end

# ---------------------------------------------------------------------------
# LookupTable C99 Serialization & TableAeroModel C99 / FMI 2.0 Codegen
# ---------------------------------------------------------------------------

function _c_array_literal(vals::AbstractArray{<:Real})
    return join((_c_double(v) for v in vals), ", ")
end

function _emit_c_lookup_table(prefix::String, tbl::LookupTable{N}) where {N}
    knots = tbl.itp.itp.knots
    coefs = tbl.itp.itp.coefs
    if tbl.itp.et isa Throw
        throw(ArgumentError("C99 codegen does not support LookupTable with Throw() extrapolation; use Flat() or Line()"))
    end
    extrap_line = tbl.itp.et isa Line ? 1 : 0

    buf = IOBuffer()
    for d in 1:N
        ax = knots[d]
        println(buf, "static const int $(prefix)_N$(d) = $(length(ax));")
        println(buf, "static const double $(prefix)_AX$(d)[$(length(ax))] = {$(_c_array_literal(ax))};")
    end
    println(buf, "static const int $(prefix)_EXTRAP_LINE = $(extrap_line);")
    println(buf, "static const double $(prefix)_DATA[$(length(coefs))] = {$(_c_array_literal(vec(coefs)))};")

    axis_c_names = ("alpha", "beta", "mach")
    ids = ntuple(d -> _aero_axis_id(tbl.axis_names[d]), N)
    used_alpha = any(==(1), ids)
    used_beta = any(==(2), ids)
    used_mach = any(==(3), ids)
    unused_stmts = join(
        filter(!isempty, [
            used_alpha ? "" : "(void)alpha;",
            used_beta ? "" : "(void)beta;",
            used_mach ? "" : "(void)mach;",
        ]),
        " ",
    )

    if N == 1
        arg1 = axis_c_names[ids[1]]
        println(buf, """
        static inline double $(prefix)_eval(double alpha, double beta, double mach) {
            $(unused_stmts)
            return asl_interp_1d($(prefix)_AX1, $(prefix)_N1, $(prefix)_DATA, $(prefix)_EXTRAP_LINE, $(arg1));
        }""")
    elseif N == 2
        arg1 = axis_c_names[ids[1]]
        arg2 = axis_c_names[ids[2]]
        println(buf, """
        static inline double $(prefix)_eval(double alpha, double beta, double mach) {
            $(unused_stmts)
            return asl_interp_2d($(prefix)_AX1, $(prefix)_N1, $(prefix)_AX2, $(prefix)_N2, $(prefix)_DATA, $(prefix)_EXTRAP_LINE, $(arg1), $(arg2));
        }""")
    elseif N == 3
        arg1 = axis_c_names[ids[1]]
        arg2 = axis_c_names[ids[2]]
        arg3 = axis_c_names[ids[3]]
        println(buf, """
        static inline double $(prefix)_eval(double alpha, double beta, double mach) {
            $(unused_stmts)
            return asl_interp_3d($(prefix)_AX1, $(prefix)_N1, $(prefix)_AX2, $(prefix)_N2, $(prefix)_AX3, $(prefix)_N3, $(prefix)_DATA, $(prefix)_EXTRAP_LINE, $(arg1), $(arg2), $(arg3));
        }""")
    else
        throw(ArgumentError("C99 codegen supports 1D, 2D, and 3D LookupTables, got $(N)D"))
    end
    return String(take!(buf))
end

"""
    export_c_model(model::AircraftModel{<:MassProperties,<:TableAeroModel,<:SimpleJetEngine},
                   out_dir::AbstractString; model_name::AbstractString="asl_aircraft")
        -> NamedTuple{(:header_path, :source_path, :xml_path)}

Generate standalone, zero-allocation C99 code (`<model_name>.h`, `<model_name>.c`) and
an FMI 2.0 Co-Simulation `modelDescription.xml` for a nonlinear `TableAeroModel` aircraft,
serializing 1D/2D/3D `LookupTable`s into static `const double` arrays and binary-search
linear interpolators.
"""
function export_c_model(
    model::AircraftModel{<:MassProperties,<:TableAeroModel,<:SimpleJetEngine},
    out_dir::AbstractString;
    model_name::AbstractString="asl_aircraft",
    fmi_type::Symbol=:both,
)
    _validate_c_model_name(model_name)
    model.gear === nothing || throw(ArgumentError(
        "C99 codegen does not support landing gear models; pass an AircraftModel with gear=nothing",
    ))
    mkpath(out_dir)
    h_path = joinpath(out_dir, "$(model_name).h")
    c_path = joinpath(out_dir, "$(model_name).c")
    xml_path = joinpath(out_dir, "modelDescription.xml")

    m = model.mass
    a = model.aero
    g = a.geom
    e = model.propulsion

    guard = uppercase(replace(model_name, r"[^A-Za-z0-9]" => "_")) * "_H"

    header_src = """
    #ifndef $(guard)
    #define $(guard)

    $(_c_export_macro())

    #ifdef __cplusplus
    extern "C" {
    #endif

    /* Pure 6-DOF RHS: x[13] = [N,E,D, u,v,w, qw,qx,qy,qz, p,q,r], u_ctrl[4] = [da,de,dr,dt] */
    ASL_FMI_EXPORT void asl_aircraft_rhs(const double x[13], const double u_ctrl[4], double t, double dx[13]);

    /* Fixed-step RK4 integration of 6-DOF aircraft over dt [s] */
    ASL_FMI_EXPORT void asl_aircraft_step_rk4(double x[13], const double u_ctrl[4], double t, double dt);

    #ifdef __cplusplus
    }
    #endif

    #endif /* $(guard) */
    """

    tables_c = join([
        _emit_c_lookup_table("ASL_TBL_CL", a.CL_table),
        _emit_c_lookup_table("ASL_TBL_CD", a.CD_table),
        _emit_c_lookup_table("ASL_TBL_CY", a.CY_table),
        _emit_c_lookup_table("ASL_TBL_Cl", a.Cl_table),
        _emit_c_lookup_table("ASL_TBL_Cm", a.Cm_table),
        _emit_c_lookup_table("ASL_TBL_Cn", a.Cn_table),
    ], "\n")

    c_src = """
    #include "$(model_name).h"
    #include <math.h>
    #include <stdlib.h>
    #include <string.h>

    /* Embedded AircraftModel parameters (SI units) */
    static const double ASL_G0 = 9.80665;
    static const double ASL_R_AIR = 287.05287;
    static const double ASL_GAMMA_AIR = 1.4;
    static const double ASL_RHO0 = 1.225;

    static const double ASL_MASS = $(_c_double(m.mass));
    static const double ASL_CG[3] = {$(_c_double(m.cg[1])), $(_c_double(m.cg[2])), $(_c_double(m.cg[3]))};
    static const double ASL_J[9] = {
        $(_c_double(m.inertia[1,1])), $(_c_double(m.inertia[1,2])), $(_c_double(m.inertia[1,3])),
        $(_c_double(m.inertia[2,1])), $(_c_double(m.inertia[2,2])), $(_c_double(m.inertia[2,3])),
        $(_c_double(m.inertia[3,1])), $(_c_double(m.inertia[3,2])), $(_c_double(m.inertia[3,3]))
    };
    static const double ASL_JINV[9] = {
        $(_c_double(m.inv_inertia[1,1])), $(_c_double(m.inv_inertia[1,2])), $(_c_double(m.inv_inertia[1,3])),
        $(_c_double(m.inv_inertia[2,1])), $(_c_double(m.inv_inertia[2,2])), $(_c_double(m.inv_inertia[2,3])),
        $(_c_double(m.inv_inertia[3,1])), $(_c_double(m.inv_inertia[3,2])), $(_c_double(m.inv_inertia[3,3]))
    };

    static const double ASL_S = $(_c_double(g.S));
    static const double ASL_B = $(_c_double(g.b));
    static const double ASL_CBAR = $(_c_double(g.c_bar));
    static const double ASL_AERO_REF[3] = {$(_c_double(g.aero_ref[1])), $(_c_double(g.aero_ref[2])), $(_c_double(g.aero_ref[3]))};

    /* Dynamic and control derivatives */
    static const double ASL_CLQ  = $(_c_double(a.CLq));
    static const double ASL_CYP  = $(_c_double(a.CYp));
    static const double ASL_CYR  = $(_c_double(a.CYr));
    static const double ASL_CLP  = $(_c_double(a.Clp));
    static const double ASL_CLR  = $(_c_double(a.Clr));
    static const double ASL_CMQ  = $(_c_double(a.Cmq));
    static const double ASL_CNP  = $(_c_double(a.Cnp));
    static const double ASL_CNR  = $(_c_double(a.Cnr));

    static const double ASL_CLDE = $(_c_double(a.CLde));
    static const double ASL_CDDE = $(_c_double(a.CDde));
    static const double ASL_CYDA = $(_c_double(a.CYda));
    static const double ASL_CYDR = $(_c_double(a.CYdr));
    static const double ASL_CLDA = $(_c_double(a.Clda));
    static const double ASL_CLDR = $(_c_double(a.Cldr));
    static const double ASL_CMDE = $(_c_double(a.Cmde));
    static const double ASL_CNDA = $(_c_double(a.Cnda));
    static const double ASL_CNDR = $(_c_double(a.Cndr));

    static const double ASL_TMAX = $(_c_double(e.T_max_sl));
    static const double ASL_NRHO = $(_c_double(e.n_rho));
    static const double ASL_KMACH = $(_c_double(e.k_mach));
    static const double ASL_ENG_POS[3] = {$(_c_double(e.position[1])), $(_c_double(e.position[2])), $(_c_double(e.position[3]))};
    static const double ASL_ENG_DIR[3] = {$(_c_double(e.direction[1])), $(_c_double(e.direction[2])), $(_c_double(e.direction[3]))};

    static inline double clamp_d(double x, double lo, double hi) {
        return x < lo ? lo : (x > hi ? hi : x);
    }

    static inline void asl_find_bracket(const double *ax, int n, double x, int extrap_line, int *idx_out, double *t_out) {
        if (x <= ax[0]) {
            *idx_out = 0;
            *t_out = extrap_line ? (x - ax[0]) / (ax[1] - ax[0]) : 0.0;
            return;
        }
        if (x >= ax[n - 1]) {
            *idx_out = n - 2;
            *t_out = extrap_line ? (1.0 + (x - ax[n - 1]) / (ax[n - 1] - ax[n - 2])) : 1.0;
            return;
        }
        int lo = 0, hi = n - 2;
        while (lo <= hi) {
            int mid = lo + ((hi - lo) >> 1);
            if (x < ax[mid]) {
                hi = mid - 1;
            } else if (x > ax[mid + 1]) {
                lo = mid + 1;
            } else {
                *idx_out = mid;
                *t_out = (x - ax[mid]) / (ax[mid + 1] - ax[mid]);
                return;
            }
        }
        *idx_out = n - 2;
        *t_out = 1.0;
    }

    static inline double asl_interp_1d(const double *ax0, int n0, const double *data, int extrap_line, double x0) {
        int i0; double t0;
        asl_find_bracket(ax0, n0, x0, extrap_line, &i0, &t0);
        return data[i0] + t0 * (data[i0 + 1] - data[i0]);
    }

    static inline double asl_interp_2d(const double *ax0, int n0, const double *ax1, int n1,
                                       const double *data, int extrap_line, double x0, double x1) {
        int i0, i1; double t0, t1;
        asl_find_bracket(ax0, n0, x0, extrap_line, &i0, &t0);
        asl_find_bracket(ax1, n1, x1, extrap_line, &i1, &t1);
        double v00 = data[i0 + n0 * i1];
        double v10 = data[(i0 + 1) + n0 * i1];
        double v01 = data[i0 + n0 * (i1 + 1)];
        double v11 = data[(i0 + 1) + n0 * (i1 + 1)];
        double v0 = v00 + t0 * (v10 - v00);
        double v1 = v01 + t0 * (v11 - v01);
        return v0 + t1 * (v1 - v0);
    }

    static inline double asl_interp_3d(const double *ax0, int n0, const double *ax1, int n1, const double *ax2, int n2,
                                       const double *data, int extrap_line, double x0, double x1, double x2) {
        int i0, i1, i2; double t0, t1, t2;
        asl_find_bracket(ax0, n0, x0, extrap_line, &i0, &t0);
        asl_find_bracket(ax1, n1, x1, extrap_line, &i1, &t1);
        asl_find_bracket(ax2, n2, x2, extrap_line, &i2, &t2);
        int s2 = n0 * n1;
        int b00 = i0 + n0 * i1 + s2 * i2;
        int b01 = i0 + n0 * (i1 + 1) + s2 * i2;
        int b10 = i0 + n0 * i1 + s2 * (i2 + 1);
        int b11 = i0 + n0 * (i1 + 1) + s2 * (i2 + 1);
        double c00 = data[b00] + t0 * (data[b00 + 1] - data[b00]);
        double c01 = data[b01] + t0 * (data[b01 + 1] - data[b01]);
        double c10 = data[b10] + t0 * (data[b10 + 1] - data[b10]);
        double c11 = data[b11] + t0 * (data[b11 + 1] - data[b11]);
        double c0 = c00 + t1 * (c01 - c00);
        double c1 = c10 + t1 * (c11 - c10);
        return c0 + t2 * (c1 - c0);
    }

    $(tables_c)

    static void isa_atmosphere_c(double alt, double *rho_out, double *a_out) {
        static const double h_base[7] = {0.0, 11000.0, 20000.0, 32000.0, 47000.0, 51000.0, 71000.0};
        static const double t_base[7] = {288.15, 216.65, 216.65, 228.65, 270.65, 270.65, 214.65};
        static const double p_base[7] = {101325.0, 22632.06397346291, 5474.8886696777745,
                                         868.0186847552279, 110.90630555496608, 66.93887311868734, 3.956420428040732};
        static const double lapse[7]  = {-0.0065, 0.0, 0.001, 0.0028, 0.0, -0.0028, -0.002};
        double z = clamp_d(alt, -5000.0, 86000.0);
        double h = 6356766.0 * z / (6356766.0 + z);
        int idx = 0;
        for (int i = 6; i >= 1; --i) {
            if (h >= h_base[i]) { idx = i; break; }
        }
        double dh = h - h_base[idx];
        double L = lapse[idx];
        double Tb = t_base[idx];
        double T = Tb + L * dh;
        double P = (L == 0.0) ? p_base[idx] * exp(-ASL_G0 * dh / (ASL_R_AIR * Tb))
                              : p_base[idx] * pow(T / Tb, -ASL_G0 / (ASL_R_AIR * L));
        if (T < 1.0) T = 1.0;
        *rho_out = P / (ASL_R_AIR * T);
        *a_out = sqrt(ASL_GAMMA_AIR * ASL_R_AIR * T);
    }

    void asl_aircraft_rhs(const double x[13], const double u_ctrl[4], double t, double dx[13]) {
        (void)t;
        if (!x || !u_ctrl || !dx) return;
        double u = x[3], v = x[4], w = x[5];
        double qw = x[6], qx = x[7], qy = x[8], qz = x[9];
        double p = x[10], q = x[11], r = x[12];
        double nrm = sqrt(qw*qw + qx*qx + qy*qy + qz*qz);
        double wq = 1.0, xq = 0.0, yq = 0.0, zq = 0.0;
        if (nrm > 1e-12) {
            double inv_n = 1.0 / nrm;
            wq = qw*inv_n; xq = qx*inv_n; yq = qy*inv_n; zq = qz*inv_n;
        }

        double C00 = 1.0 - 2.0*(yq*yq + zq*zq), C01 = 2.0*(xq*yq - wq*zq),       C02 = 2.0*(xq*zq + wq*yq);
        double C10 = 2.0*(xq*yq + wq*zq),       C11 = 1.0 - 2.0*(xq*xq + zq*zq), C12 = 2.0*(yq*zq - wq*xq);
        double C20 = 2.0*(xq*zq - wq*yq),       C21 = 2.0*(yq*zq + wq*xq),       C22 = 1.0 - 2.0*(xq*xq + yq*yq);

        double alt = -x[2];
        double rho = 1.225, a_snd = 340.294;
        isa_atmosphere_c(alt, &rho, &a_snd);

        double V = sqrt(u*u + v*v + w*w);
        double alpha = (V > 1e-12) ? atan2(w, u) : 0.0;
        double beta  = (V > 1e-12) ? asin(clamp_d(v / V, -1.0, 1.0)) : 0.0;
        double mach  = V / a_snd;
        double qbar  = 0.5 * rho * V * V;

        double inv_2V = (V > 1e-3) ? (0.5 / V) : 0.0;
        double ph = p * ASL_B * inv_2V;
        double qh = q * ASL_CBAR * inv_2V;
        double rh = r * ASL_B * inv_2V;

        double da = u_ctrl[0], de = u_ctrl[1], dr = u_ctrl[2], dt_cmd = clamp_d(u_ctrl[3], 0.0, 1.0);

        double CL_tbl = ASL_TBL_CL_eval(alpha, beta, mach);
        double CD_tbl = ASL_TBL_CD_eval(alpha, beta, mach);
        double CY_tbl = ASL_TBL_CY_eval(alpha, beta, mach);
        double Cl_tbl = ASL_TBL_Cl_eval(alpha, beta, mach);
        double Cm_tbl = ASL_TBL_Cm_eval(alpha, beta, mach);
        double Cn_tbl = ASL_TBL_Cn_eval(alpha, beta, mach);

        double CL = CL_tbl + ASL_CLQ * qh + ASL_CLDE * de;
        double abs_de_smooth = sqrt(de * de + 1e-12) - 1e-6;
        double CD = CD_tbl + ASL_CDDE * abs_de_smooth;
        if (isfinite(alt) && alt < ASL_B) {
            double h_ratio = (alt > 0.0 ? alt : 0.0) / ASL_B;
            double t_ge = 16.0 * h_ratio;
            double ge_factor = (t_ge * t_ge) / (1.0 + t_ge * t_ge);
            double ar = (ASL_B * ASL_B) / ASL_S;
            CD -= (1.0 - ge_factor) * (CL * CL) / (3.14159265358979323846 * ar);
        }
        if (CD < 0.0) CD = 0.0;
        double CY = CY_tbl + ASL_CYP * ph + ASL_CYR * rh + ASL_CYDA * da + ASL_CYDR * dr;

        double Cl = Cl_tbl + ASL_CLP * ph + ASL_CLR * rh + ASL_CLDA * da + ASL_CLDR * dr;
        double Cm = Cm_tbl + ASL_CMQ * qh + ASL_CMDE * de;
        double Cn = Cn_tbl + ASL_CNP * ph + ASL_CNR * rh + ASL_CNDA * da + ASL_CNDR * dr;

        double qS = qbar * ASL_S;
        double Fwx = -qS * CD, Fwy = qS * CY, Fwz = -qS * CL;
        double sa = sin(alpha), ca = cos(alpha);
        double sb = sin(beta),  cb = cos(beta);

        double Fa_x = (ca*cb)*Fwx + (-ca*sb)*Fwy + (-sa)*Fwz;
        double Fa_y = (sb)*Fwx    + (cb)*Fwy;
        double Fa_z = (sa*cb)*Fwx + (-sa*sb)*Fwy + (ca)*Fwz;

        double ra_x = ASL_AERO_REF[0] - ASL_CG[0];
        double ra_y = ASL_AERO_REF[1] - ASL_CG[1];
        double ra_z = ASL_AERO_REF[2] - ASL_CG[2];
        double Ma_x = qS * ASL_B * Cl    + (ra_y*Fa_z - ra_z*Fa_y);
        double Ma_y = qS * ASL_CBAR * Cm + (ra_z*Fa_x - ra_x*Fa_z);
        double Ma_z = qS * ASL_B * Cn    + (ra_x*Fa_y - ra_y*Fa_x);

        double sigma = rho / ASL_RHO0;
        if (sigma < 0.0) sigma = 0.0;
        double mfac = 1.0 + ASL_KMACH * mach;
        if (mfac < 0.0) mfac = 0.0;
        double T_mag = dt_cmd * ASL_TMAX * pow(sigma, ASL_NRHO) * mfac;
        double Fp_x = T_mag * ASL_ENG_DIR[0];
        double Fp_y = T_mag * ASL_ENG_DIR[1];
        double Fp_z = T_mag * ASL_ENG_DIR[2];
        double rp_x = ASL_ENG_POS[0] - ASL_CG[0];
        double rp_y = ASL_ENG_POS[1] - ASL_CG[1];
        double rp_z = ASL_ENG_POS[2] - ASL_CG[2];
        double Mp_x = rp_y*Fp_z - rp_z*Fp_y;
        double Mp_y = rp_z*Fp_x - rp_x*Fp_z;
        double Mp_z = rp_x*Fp_y - rp_y*Fp_x;

        double Fx = Fa_x + Fp_x, Fy = Fa_y + Fp_y, Fz = Fa_z + Fp_z;
        double Mx = Ma_x + Mp_x, My = Ma_y + Mp_y, Mz = Ma_z + Mp_z;

        dx[0] = C00*u + C01*v + C02*w;
        dx[1] = C10*u + C11*v + C12*w;
        dx[2] = C20*u + C21*v + C22*w;

        dx[3] = Fx / ASL_MASS + C20*ASL_G0 - (q*w - r*v);
        dx[4] = Fy / ASL_MASS + C21*ASL_G0 - (r*u - p*w);
        dx[5] = Fz / ASL_MASS + C22*ASL_G0 - (p*v - q*u);

        double qerr = 1.0 - (qw*qw + qx*qx + qy*qy + qz*qz);
        double corr = 10.0 * qerr;
        dx[6] = -0.5*(qx*p + qy*q + qz*r) + corr*qw;
        dx[7] =  0.5*(qw*p + qy*r - qz*q) + corr*qx;
        dx[8] =  0.5*(qw*q - qx*r + qz*p) + corr*qy;
        dx[9] =  0.5*(qw*r + qx*q - qy*p) + corr*qz;

        double Jw0 = ASL_J[0]*p + ASL_J[1]*q + ASL_J[2]*r;
        double Jw1 = ASL_J[3]*p + ASL_J[4]*q + ASL_J[5]*r;
        double Jw2 = ASL_J[6]*p + ASL_J[7]*q + ASL_J[8]*r;
        double tau0 = Mx - (q*Jw2 - r*Jw1);
        double tau1 = My - (r*Jw0 - p*Jw2);
        double tau2 = Mz - (p*Jw1 - q*Jw0);
        dx[10] = ASL_JINV[0]*tau0 + ASL_JINV[1]*tau1 + ASL_JINV[2]*tau2;
        dx[11] = ASL_JINV[3]*tau0 + ASL_JINV[4]*tau1 + ASL_JINV[5]*tau2;
        dx[12] = ASL_JINV[6]*tau0 + ASL_JINV[7]*tau1 + ASL_JINV[8]*tau2;
    }

    void asl_aircraft_step_rk4(double x[13], const double u_ctrl[4], double t, double dt) {
        if (!x || !u_ctrl) return;
        double k1[13], k2[13], k3[13], k4[13], tmp[13];
        asl_aircraft_rhs(x, u_ctrl, t, k1);
        for (int i = 0; i < 13; ++i) tmp[i] = x[i] + 0.5*dt*k1[i];
        asl_aircraft_rhs(tmp, u_ctrl, t + 0.5*dt, k2);
        for (int i = 0; i < 13; ++i) tmp[i] = x[i] + 0.5*dt*k2[i];
        asl_aircraft_rhs(tmp, u_ctrl, t + 0.5*dt, k3);
        for (int i = 0; i < 13; ++i) tmp[i] = x[i] + dt*k3[i];
        asl_aircraft_rhs(tmp, u_ctrl, t + dt, k4);
        for (int i = 0; i < 13; ++i) {
            x[i] += (dt / 6.0) * (k1[i] + 2.0*k2[i] + 2.0*k3[i] + k4[i]);
        }
    }

    $(_fmi2_common_and_me_c_abi())
    """

    xml_src = _fmi2_model_description(model_name; fmi_type=fmi_type)

    write(h_path, header_src)
    write(c_path, c_src)
    write(xml_path, xml_src)
    return (header_path=h_path, source_path=c_path, xml_path=xml_path)
end

# ---------------------------------------------------------------------------
# ErrorStateEKF Zero-Allocation C99 Code Generation
# ---------------------------------------------------------------------------

"""
    export_c_ekf(ekf::ErrorStateEKF, out_dir::AbstractString;
                 model_name::AbstractString="asl_ekf")
        -> NamedTuple{(:header_path, :source_path)}

Generate standalone, zero-allocation C99 code (`<model_name>.h`, `<model_name>.c`)
implementing strapdown INS mechanization (`asl_ekf_ins_propagate`) and the 15-state
Error-State Extended Kalman Filter (`asl_ekf_predict`, `asl_ekf_update_gnss`,
`asl_ekf_update_baro`, `asl_ekf_update_mag`), initialized from `ekf`.
"""
function export_c_ekf(
    ekf::ErrorStateEKF,
    out_dir::AbstractString;
    model_name::AbstractString="asl_ekf",
)
    _validate_c_model_name(model_name)
    mkpath(out_dir)
    h_path = joinpath(out_dir, "$(model_name).h")
    c_path = joinpath(out_dir, "$(model_name).c")
    guard = uppercase(replace(model_name, r"[^A-Za-z0-9]" => "_")) * "_H"

    s = ekf.state
    P_rowmajor = Float64[ekf.P[i, j] for i in 1:15 for j in 1:15]

    header_src = """
    #ifndef $(guard)
    #define $(guard)

    $(_c_export_macro())

    #ifdef __cplusplus
    extern "C" {
    #endif

    typedef struct {
        double pos_n[3];
        double vel_n[3];
        double quat[4];       /* scalar-first [qw, qx, qy, qz] body-to-NED */
        double accel_bias[3];
        double gyro_bias[3];
        double P[225];        /* 15x15 row-major error covariance */
        double q_accel;
        double q_gyro;
        double q_accel_bias;
        double q_gyro_bias;
    } AslEkfState;

    /* Initialize AslEkfState with embedded initial state, P0, and process noise */
    ASL_FMI_EXPORT void asl_ekf_init(AslEkfState *ekf);

    /* Zero-allocation strapdown INS mechanization step (aliasing-safe) */
    ASL_FMI_EXPORT void asl_ekf_ins_propagate(
        const double pos_n[3], const double vel_n[3], const double quat[4],
        const double accel_bias[3], const double gyro_bias[3],
        const double f_meas[3], const double omega_meas[3],
        double dt, double g,
        double pos_out[3], double vel_out[3], double quat_out[4]
    );

    /* EKF time update (state + 15x15 covariance propagation) */
    ASL_FMI_EXPORT void asl_ekf_predict(
        AslEkfState *ekf,
        const double f_meas[3], const double omega_meas[3],
        double dt, double g
    );

    /* EKF GNSS position + velocity measurement update (R_pos, R_vel are 3x3 row-major) */
    ASL_FMI_EXPORT void asl_ekf_update_gnss(
        AslEkfState *ekf,
        const double pos_meas[3], const double vel_meas[3],
        const double R_pos[9], const double R_vel[9]
    );

    /* EKF barometric altitude measurement update (altitude = -pos_n[2]) */
    ASL_FMI_EXPORT void asl_ekf_update_baro(AslEkfState *ekf, double alt_meas, double R_baro);

    /* EKF 3-axis magnetometer measurement update (R_mag is 3x3 row-major) */
    ASL_FMI_EXPORT void asl_ekf_update_mag(
        AslEkfState *ekf,
        const double mag_meas_b[3], const double mag_ref_n[3],
        const double R_mag[9]
    );

    #ifdef __cplusplus
    }
    #endif

    #endif /* $(guard) */
    """

    c_src = """
    #include "$(model_name).h"
    #include <math.h>
    #include <string.h>

    static const double ASL_EKF_INIT_POS[3] = {$(_c_double(s.pos_n[1])), $(_c_double(s.pos_n[2])), $(_c_double(s.pos_n[3]))};
    static const double ASL_EKF_INIT_VEL[3] = {$(_c_double(s.vel_n[1])), $(_c_double(s.vel_n[2])), $(_c_double(s.vel_n[3]))};
    static const double ASL_EKF_INIT_QUAT[4] = {$(_c_double(s.quat[1])), $(_c_double(s.quat[2])), $(_c_double(s.quat[3])), $(_c_double(s.quat[4]))};
    static const double ASL_EKF_INIT_BA[3] = {$(_c_double(s.accel_bias[1])), $(_c_double(s.accel_bias[2])), $(_c_double(s.accel_bias[3]))};
    static const double ASL_EKF_INIT_BG[3] = {$(_c_double(s.gyro_bias[1])), $(_c_double(s.gyro_bias[2])), $(_c_double(s.gyro_bias[3]))};
    static const double ASL_EKF_INIT_P[225] = {
        $(_c_array_literal(P_rowmajor))
    };

    static inline void ekf_quat_normalize(double q[4]) {
        double nrm = sqrt(q[0]*q[0] + q[1]*q[1] + q[2]*q[2] + q[3]*q[3]);
        if (nrm > 1e-12) {
            double inv_n = 1.0 / nrm;
            q[0] *= inv_n; q[1] *= inv_n; q[2] *= inv_n; q[3] *= inv_n;
        } else {
            q[0] = 1.0; q[1] = 0.0; q[2] = 0.0; q[3] = 0.0;
        }
    }

    static inline void ekf_quat_mul(const double a[4], const double b[4], double out[4]) {
        double w1 = a[0], x1 = a[1], y1 = a[2], z1 = a[3];
        double w2 = b[0], x2 = b[1], y2 = b[2], z2 = b[3];
        out[0] = w1*w2 - x1*x2 - y1*y2 - z1*z2;
        out[1] = w1*x2 + x1*w2 + y1*z2 - z1*y2;
        out[2] = w1*y2 - x1*z2 + y1*w2 + z1*x2;
        out[3] = w1*z2 + x1*y2 - y1*x2 + z1*w2;
        ekf_quat_normalize(out);
    }

    static inline void ekf_rotvec_to_quat(const double rv[3], double q[4]) {
        double ang = sqrt(rv[0]*rv[0] + rv[1]*rv[1] + rv[2]*rv[2]);
        if (ang < 1e-8) {
            q[0] = 1.0;
            q[1] = 0.5 * rv[0];
            q[2] = 0.5 * rv[1];
            q[3] = 0.5 * rv[2];
        } else {
            double half = 0.5 * ang;
            double s = sin(half) / ang;
            q[0] = cos(half);
            q[1] = s * rv[0];
            q[2] = s * rv[1];
            q[3] = s * rv[2];
        }
    }

    static inline void ekf_dcm_n_from_b(const double q[4], double C[9]) {
        double w = q[0], x = q[1], y = q[2], z = q[3];
        C[0] = 1.0 - 2.0*(y*y + z*z); C[1] = 2.0*(x*y - w*z);       C[2] = 2.0*(x*z + w*y);
        C[3] = 2.0*(x*y + w*z);       C[4] = 1.0 - 2.0*(x*x + z*z); C[5] = 2.0*(y*z - w*x);
        C[6] = 2.0*(x*z - w*y);       C[7] = 2.0*(y*z + w*x);       C[8] = 1.0 - 2.0*(x*x + y*y);
    }

    static inline void ekf_hat_so3(const double v[3], double M[9]) {
        M[0] =  0.0;  M[1] = -v[2]; M[2] =  v[1];
        M[3] =  v[2]; M[4] =  0.0;  M[5] = -v[0];
        M[6] = -v[1]; M[7] =  v[0]; M[8] =  0.0;
    }

    /* Invert small m x m matrix (m <= 6) via Gauss-Jordan with partial pivoting */
    static int ekf_invert_small(int m, const double *A, double *Ainv) {
        double aug[6][12];
        for (int i = 0; i < m; ++i) {
            for (int j = 0; j < m; ++j) {
                aug[i][j] = A[i * m + j];
                aug[i][m + j] = (i == j) ? 1.0 : 0.0;
            }
        }
        for (int col = 0; col < m; ++col) {
            int piv = col;
            double maxv = fabs(aug[col][col]);
            for (int r = col + 1; r < m; ++r) {
                double v = fabs(aug[r][col]);
                if (v > maxv) { maxv = v; piv = r; }
            }
            if (maxv < 1e-18) return -1;
            if (piv != col) {
                for (int j = 0; j < 2 * m; ++j) {
                    double tmp = aug[col][j];
                    aug[col][j] = aug[piv][j];
                    aug[piv][j] = tmp;
                }
            }
            double inv_d = 1.0 / aug[col][col];
            for (int j = 0; j < 2 * m; ++j) aug[col][j] *= inv_d;
            for (int r = 0; r < m; ++r) {
                if (r == col) continue;
                double f = aug[r][col];
                if (f != 0.0) {
                    for (int j = 0; j < 2 * m; ++j) {
                        aug[r][j] -= f * aug[col][j];
                    }
                }
            }
        }
        for (int i = 0; i < m; ++i) {
            for (int j = 0; j < m; ++j) {
                Ainv[i * m + j] = aug[i][m + j];
            }
        }
        return 0;
    }

    static void ekf_inject_error(AslEkfState *ekf, const double dx[15]) {
        for (int i = 0; i < 3; ++i) {
            ekf->pos_n[i] += dx[i];
            ekf->vel_n[i] += dx[3 + i];
            ekf->accel_bias[i] += dx[9 + i];
            ekf->gyro_bias[i] += dx[12 + i];
        }
        double dq[4], q_new[4];
        ekf_rotvec_to_quat(&dx[6], dq);
        ekf_quat_mul(ekf->quat, dq, q_new);
        memcpy(ekf->quat, q_new, 4 * sizeof(double));
    }

    static void ekf_kalman_update(AslEkfState *ekf, int m, const double *H, const double *y, const double *R) {
        double PHt[15 * 6];
        double S[6 * 6];
        double Sinv[6 * 6];
        double K[15 * 6];
        double dx[15];
        double I_KH[15 * 15];
        double tmp1[15 * 15];
        double P_new[15 * 15];

        /* PHt = P * H^T (15 x m) */
        for (int i = 0; i < 15; ++i) {
            for (int j = 0; j < m; ++j) {
                double sum = 0.0;
                for (int k = 0; k < 15; ++k) {
                    sum += ekf->P[i * 15 + k] * H[j * 15 + k];
                }
                PHt[i * m + j] = sum;
            }
        }

        /* S = H * PHt + R (m x m) */
        for (int i = 0; i < m; ++i) {
            for (int j = 0; j < m; ++j) {
                double sum = R[i * m + j];
                for (int k = 0; k < 15; ++k) {
                    sum += H[i * 15 + k] * PHt[k * m + j];
                }
                S[i * m + j] = sum;
            }
        }

        if (ekf_invert_small(m, S, Sinv) != 0) return;

        /* K = PHt * Sinv (15 x m) */
        for (int i = 0; i < 15; ++i) {
            for (int j = 0; j < m; ++j) {
                double sum = 0.0;
                for (int k = 0; k < m; ++k) {
                    sum += PHt[i * m + k] * Sinv[k * m + j];
                }
                K[i * m + j] = sum;
            }
        }

        /* dx = K * y (15) */
        for (int i = 0; i < 15; ++i) {
            double sum = 0.0;
            for (int j = 0; j < m; ++j) {
                sum += K[i * m + j] * y[j];
            }
            dx[i] = sum;
        }

        /* I_KH = I - K * H (15 x 15) */
        for (int i = 0; i < 15; ++i) {
            for (int j = 0; j < 15; ++j) {
                double sum = (i == j) ? 1.0 : 0.0;
                for (int k = 0; k < m; ++k) {
                    sum -= K[i * m + k] * H[k * 15 + j];
                }
                I_KH[i * 15 + j] = sum;
            }
        }

        /* tmp1 = I_KH * P (15 x 15) */
        for (int i = 0; i < 15; ++i) {
            for (int j = 0; j < 15; ++j) {
                double sum = 0.0;
                for (int k = 0; k < 15; ++k) {
                    sum += I_KH[i * 15 + k] * ekf->P[k * 15 + j];
                }
                tmp1[i * 15 + j] = sum;
            }
        }

        /* P_new = tmp1 * I_KH^T + K * R * K^T */
        double KR[15 * 6];
        for (int i = 0; i < 15; ++i) {
            for (int j = 0; j < m; ++j) {
                double sum = 0.0;
                for (int k = 0; k < m; ++k) {
                    sum += K[i * m + k] * R[k * m + j];
                }
                KR[i * m + j] = sum;
            }
        }
        for (int i = 0; i < 15; ++i) {
            for (int j = 0; j < 15; ++j) {
                double sum = 0.0;
                for (int k = 0; k < 15; ++k) {
                    sum += tmp1[i * 15 + k] * I_KH[j * 15 + k];
                }
                for (int k = 0; k < m; ++k) {
                    sum += KR[i * m + k] * K[j * m + k];
                }
                P_new[i * 15 + j] = sum;
            }
        }

        for (int i = 0; i < 15; ++i) {
            for (int j = 0; j < 15; ++j) {
                ekf->P[i * 15 + j] = 0.5 * (P_new[i * 15 + j] + P_new[j * 15 + i]);
            }
        }

        ekf_inject_error(ekf, dx);
    }

    void asl_ekf_init(AslEkfState *ekf) {
        if (!ekf) return;
        memcpy(ekf->pos_n, ASL_EKF_INIT_POS, 3 * sizeof(double));
        memcpy(ekf->vel_n, ASL_EKF_INIT_VEL, 3 * sizeof(double));
        memcpy(ekf->quat, ASL_EKF_INIT_QUAT, 4 * sizeof(double));
        memcpy(ekf->accel_bias, ASL_EKF_INIT_BA, 3 * sizeof(double));
        memcpy(ekf->gyro_bias, ASL_EKF_INIT_BG, 3 * sizeof(double));
        memcpy(ekf->P, ASL_EKF_INIT_P, 225 * sizeof(double));
        ekf->q_accel = $(_c_double(ekf.q_accel));
        ekf->q_gyro = $(_c_double(ekf.q_gyro));
        ekf->q_accel_bias = $(_c_double(ekf.q_accel_bias));
        ekf->q_gyro_bias = $(_c_double(ekf.q_gyro_bias));
    }

    void asl_ekf_ins_propagate(
        const double pos_n[3], const double vel_n[3], const double quat[4],
        const double accel_bias[3], const double gyro_bias[3],
        const double f_meas[3], const double omega_meas[3],
        double dt, double g,
        double pos_out[3], double vel_out[3], double quat_out[4]
    ) {
        if (!pos_n || !vel_n || !quat || !accel_bias || !gyro_bias ||
            !f_meas || !omega_meas || !pos_out || !vel_out || !quat_out) return;
        /* Local copies make the routine safe when output pointers alias input pointers */
        double p0[3] = {pos_n[0], pos_n[1], pos_n[2]};
        double v0[3] = {vel_n[0], vel_n[1], vel_n[2]};
        double q0[4] = {quat[0], quat[1], quat[2], quat[3]};
        double q1[4];
        double f_corr[3], w_corr[3], rv[3], dq[4], C_old[9], C_new[9], a_n[3];
        for (int i = 0; i < 3; ++i) {
            f_corr[i] = f_meas[i] - accel_bias[i];
            w_corr[i] = omega_meas[i] - gyro_bias[i];
            rv[i] = w_corr[i] * dt;
        }
        ekf_rotvec_to_quat(rv, dq);
        ekf_quat_mul(q0, dq, q1);
        ekf_dcm_n_from_b(q0, C_old);
        ekf_dcm_n_from_b(q1, C_new);

        for (int i = 0; i < 4; ++i) quat_out[i] = q1[i];
        for (int i = 0; i < 3; ++i) {
            double fc_old = C_old[i*3 + 0]*f_corr[0] + C_old[i*3 + 1]*f_corr[1] + C_old[i*3 + 2]*f_corr[2];
            double fc_new = C_new[i*3 + 0]*f_corr[0] + C_new[i*3 + 1]*f_corr[1] + C_new[i*3 + 2]*f_corr[2];
            a_n[i] = 0.5 * (fc_old + fc_new) + ((i == 2) ? g : 0.0);
            double v1 = v0[i] + a_n[i] * dt;
            vel_out[i] = v1;
            pos_out[i] = p0[i] + 0.5 * (v0[i] + v1) * dt;
        }
    }

    void asl_ekf_predict(
        AslEkfState *ekf,
        const double f_meas[3], const double omega_meas[3],
        double dt, double g
    ) {
        if (!ekf || !f_meas || !omega_meas) return;
        double f_corr[3], w_corr[3], C_nb[9], hat_f[9], hat_w[9];
        for (int i = 0; i < 3; ++i) {
            f_corr[i] = f_meas[i] - ekf->accel_bias[i];
            w_corr[i] = omega_meas[i] - ekf->gyro_bias[i];
        }
        ekf_dcm_n_from_b(ekf->quat, C_nb);
        ekf_hat_so3(f_corr, hat_f);
        ekf_hat_so3(w_corr, hat_w);

        double pos_new[3], vel_new[3], quat_new[4];
        asl_ekf_ins_propagate(
            ekf->pos_n, ekf->vel_n, ekf->quat, ekf->accel_bias, ekf->gyro_bias,
            f_meas, omega_meas, dt, g,
            pos_new, vel_new, quat_new
        );
        memcpy(ekf->pos_n, pos_new, 3 * sizeof(double));
        memcpy(ekf->vel_n, vel_new, 3 * sizeof(double));
        memcpy(ekf->quat, quat_new, 4 * sizeof(double));

        double Fc[225];
        memset(Fc, 0, sizeof(Fc));
        for (int i = 0; i < 3; ++i) {
            Fc[i * 15 + (3 + i)] = 1.0;
            Fc[(6 + i) * 15 + (12 + i)] = -1.0;
            for (int j = 0; j < 3; ++j) {
                double c_hf = 0.0;
                for (int k = 0; k < 3; ++k) c_hf += C_nb[i * 3 + k] * hat_f[k * 3 + j];
                Fc[(3 + i) * 15 + (6 + j)] = -c_hf;
                Fc[(3 + i) * 15 + (9 + j)] = -C_nb[i * 3 + j];
                Fc[(6 + i) * 15 + (6 + j)] = -hat_w[i * 3 + j];
            }
        }

        double Phi[225], Fc2[225];
        double half_dt2 = 0.5 * dt * dt;
        for (int i = 0; i < 15; ++i) {
            for (int j = 0; j < 15; ++j) {
                double s2 = 0.0;
                for (int k = 0; k < 15; ++k) s2 += Fc[i * 15 + k] * Fc[k * 15 + j];
                Fc2[i * 15 + j] = s2;
                Phi[i * 15 + j] = ((i == j) ? 1.0 : 0.0) + Fc[i * 15 + j] * dt + half_dt2 * s2;
            }
        }

        double tmpP[225], P_new[225];
        for (int i = 0; i < 15; ++i) {
            for (int j = 0; j < 15; ++j) {
                double s = 0.0;
                for (int k = 0; k < 15; ++k) s += Phi[i * 15 + k] * ekf->P[k * 15 + j];
                tmpP[i * 15 + j] = s;
            }
        }
        double qv = ekf->q_accel * ekf->q_accel * dt;
        double qg = ekf->q_gyro * ekf->q_gyro * dt;
        double qba = ekf->q_accel_bias * ekf->q_accel_bias * dt;
        double qbg = ekf->q_gyro_bias * ekf->q_gyro_bias * dt;
        for (int i = 0; i < 15; ++i) {
            for (int j = 0; j < 15; ++j) {
                double s = 0.0;
                for (int k = 0; k < 15; ++k) s += tmpP[i * 15 + k] * Phi[j * 15 + k];
                if (i == j) {
                    if (i >= 3 && i < 6) s += qv;
                    else if (i >= 6 && i < 9) s += qg;
                    else if (i >= 9 && i < 12) s += qba;
                    else if (i >= 12 && i < 15) s += qbg;
                }
                P_new[i * 15 + j] = s;
            }
        }
        for (int i = 0; i < 15; ++i) {
            for (int j = 0; j < 15; ++j) {
                ekf->P[i * 15 + j] = 0.5 * (P_new[i * 15 + j] + P_new[j * 15 + i]);
            }
        }
    }

    void asl_ekf_update_gnss(
        AslEkfState *ekf,
        const double pos_meas[3], const double vel_meas[3],
        const double R_pos[9], const double R_vel[9]
    ) {
        if (!ekf || !pos_meas || !vel_meas || !R_pos || !R_vel) return;
        double H[6 * 15];
        double y[6];
        double R[6 * 6];
        memset(H, 0, sizeof(H));
        memset(R, 0, sizeof(R));
        for (int i = 0; i < 3; ++i) {
            H[i * 15 + i] = 1.0;
            H[(3 + i) * 15 + (3 + i)] = 1.0;
            y[i] = pos_meas[i] - ekf->pos_n[i];
            y[3 + i] = vel_meas[i] - ekf->vel_n[i];
            for (int j = 0; j < 3; ++j) {
                R[i * 6 + j] = R_pos[i * 3 + j];
                R[(3 + i) * 6 + (3 + j)] = R_vel[i * 3 + j];
            }
        }
        ekf_kalman_update(ekf, 6, H, y, R);
    }

    void asl_ekf_update_baro(AslEkfState *ekf, double alt_meas, double R_baro) {
        if (!ekf) return;
        double H[15];
        memset(H, 0, sizeof(H));
        H[2] = -1.0;
        double y[1] = { alt_meas - (-ekf->pos_n[2]) };
        double R[1] = { R_baro };
        ekf_kalman_update(ekf, 1, H, y, R);
    }

    void asl_ekf_update_mag(
        AslEkfState *ekf,
        const double mag_meas_b[3], const double mag_ref_n[3],
        const double R_mag[9]
    ) {
        if (!ekf || !mag_meas_b || !mag_ref_n || !R_mag) return;
        double C_nb[9], m_pred[3], hat_m[9], y[3], H[3 * 15];
        ekf_dcm_n_from_b(ekf->quat, C_nb);
        for (int i = 0; i < 3; ++i) {
            m_pred[i] = C_nb[0*3 + i]*mag_ref_n[0] + C_nb[1*3 + i]*mag_ref_n[1] + C_nb[2*3 + i]*mag_ref_n[2];
            y[i] = mag_meas_b[i] - m_pred[i];
        }
        ekf_hat_so3(m_pred, hat_m);
        memset(H, 0, sizeof(H));
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                H[i * 15 + (6 + j)] = hat_m[i * 3 + j];
            }
        }
        ekf_kalman_update(ekf, 3, H, y, R_mag);
    }
    """

    write(h_path, header_src)
    write(c_path, c_src)
    return (header_path=h_path, source_path=c_path)
end

export_c_model(ekf::ErrorStateEKF, out_dir::AbstractString; model_name::AbstractString="asl_ekf") =
    export_c_ekf(ekf, out_dir; model_name=model_name)
