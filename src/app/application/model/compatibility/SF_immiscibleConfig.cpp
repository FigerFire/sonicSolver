/// @file SF_immiscibleConfig.cpp
/// @brief 把两个不可混溶相、界面重构、初值与边界转换为面投影所需的物理输入。
#include "app/application/model/SF_bindingParts.h"
#include <algorithm>
#include <cmath>
#include <set>
#include <limits>
#include <optional>

namespace SF::Binding {
namespace {
using P=Model::Parameters;
using Patch=FDM::InterfacePatch;
using InputData=FDM::ImmiscibleInput;
const auto& sides=Patch::sides;

double finiteNumber(const P& v,const std::string& path) {
    if(!v.is_number() || !std::isfinite(v.get<double>()))
        throw std::invalid_argument(path+" requires a finite number");
    return v.get<double>();
}

std::array<double,3> cartesian(const P& value,const std::string& path) {
    if(!value.is_array() || value.size()!=3)
        throw std::invalid_argument(path+" needs three finite Cartesian components");
    return {finiteNumber(value[0],path+".x"),finiteNumber(value[1],path+".y"),finiteNumber(value[2],path+".z")};
}
std::array<double,2> velocity(const P& value,const std::string& path) {
    if(!value.is_array() || value.size()!=3 || finiteNumber(value[2],path)!=0)
        throw std::invalid_argument(path+" needs a planar [Ux,Uy,0] velocity");
    return {finiteNumber(value[0],path),finiteNumber(value[1],path)};
}

InputData::Material material(const P& v,const std::string& id) {
    Model::Schema{{{"rho","number",true},{"mu","number",true},{"rheology","object"}},false}.validate(v,id);
    InputData::Material m{finiteNumber(v.at("rho"),id),finiteNumber(v.at("mu"),id),std::nullopt};
    if(m.rho<=0 || m.mu<=0)throw std::invalid_argument(id+" requires positive rho and dynamic mu");
    if(v.contains("rheology")) {
        const auto& law=v.at("rheology");
        const auto name=id+".rheology";
        Model::Schema{{{"enabled","boolean"},{"type","string"},{"transitionRate","number"},{"index","number"}},false}
            .validate(law,name);
        if(law.value("enabled",true)) {
            if(!law.contains("type") || law.at("type")!="regularizedPowerLaw" ||
               !law.contains("transitionRate") || !law.contains("index"))
                throw std::invalid_argument(name+" requires type: regularizedPowerLaw, transitionRate [1/s] and index");
            const double rate=finiteNumber(law.at("transitionRate"),name+".transitionRate");
            const double index=finiteNumber(law.at("index"),name+".index");
            if(rate<=0. || index<=0.)throw std::invalid_argument(name+" needs positive transitionRate and index");
            m.rheology=InputData::RegularizedPowerLaw{rate,index};
        }
    }
    return m;
}

// 点相由独立模型登记。初始列表的顺序没有物理意义，整数 ID 始终使用精确的有符号 64 位表示。
std::shared_ptr<const FDM::ParticleInput> particles(const NativeCaseSections& sections,const InputData* phases) {
    const auto& numerics=sections.numerics;
    if(!sections.particles) {
        if(numerics.contains("particles"))
            throw std::invalid_argument("Particle interpolation requires a registered particles model");
        return {};
    }
    const auto& p=*sections.particles;
    if(!p.value("enabled",true))return {};
    if(!phases)
        throw std::invalid_argument("Point motion needs the carrier's U, phase properties and signed distance");
    if(!numerics.contains("particles"))
        throw std::invalid_argument("Specify numerics.particles.interpolation for the active point equations");
    const auto& method=numerics.at("particles");
    Model::Schema{{{"interpolation","string",true},{"knotSupport","string"},{"proximity","string"},{"proximityNormal","object"},{"materialDerivative","string"},{"volumeTransport","string"},{"faceOccupancy","string"},{"displacementBound","string"},{"stokesResponse","string"},{"driftVelocity","string"},{"dragSolver","object"},{"dragBound","string"},{"projectionBound","string"},{"gasMapping","string"},{"captureConnectivity","string"},{"releaseReconstruction","string"},{"releaseGrouping","string"},{"releasePairing","string"},{"collisionDetection","string"}},false}.validate(method,"numerics.particles");
    const bool quadratic=method.at("interpolation")=="quadraticSpline";
    const bool spatial=phases->spatial();
    const std::string linear=spatial?"trilinear":"bilinear";
    if(!quadratic && method.at("interpolation")!=linear)
        throw std::invalid_argument("Point sampling needs "+linear+" or quadraticSpline on this carrier");
    if(!p.contains("motion") || !p.contains("initial") || !p.contains("intervalSteps"))
        throw std::invalid_argument("Active particles require motion, initial and intervalSteps");
    auto data=std::make_shared<FDM::ParticleInput>();
    if(quadratic)data->interpolation=FDM::ParticleInput::Interpolation::QuadraticSpline;
    if(method.contains("knotSupport")) {
        if(quadratic)throw std::invalid_argument("numerics.particles.knotSupport selects a one-sided linear cell at a knot. Use "+linear);
        const auto& rule=method.at("knotSupport");
        if(rule=="fluid")data->interpolation=FDM::ParticleInput::Interpolation::TensorLinearFluidKnots;
        else if(rule!="positive")
            throw std::invalid_argument("numerics.particles.knotSupport needs positive or fluid");
    }
    if(method.contains("proximity")) {
        if(method.at("proximity")=="plicBoundary")data->plicBoundary=true;
        else if(method.at("proximity")!=linear)
            throw std::invalid_argument("numerics.particles.proximity needs "+linear+" or plicBoundary");
    }
    if(method.contains("proximityNormal")) {
        const auto& rule=method.at("proximityNormal");
        Model::Schema{{{"enabled","boolean"},{"type","string"},{"resolutionCells","number"}},false}
            .validate(rule,"numerics.particles.proximityNormal");
        if(rule.value("enabled",true)) {
            if(!data->plicBoundary || rule.value("type","")!="shortestPath" || !rule.contains("resolutionCells"))
                throw std::invalid_argument("particles.proximityNormal requires proximity: plicBoundary, type: shortestPath and resolutionCells");
            const double resolution=finiteNumber(rule.at("resolutionCells"),"particles.proximityNormal.resolutionCells");
            if(!(resolution>0. && resolution<1.5))
                throw std::invalid_argument("particles.proximityNormal needs positive resolutionCells below half of the 3h search band");
            data->proximityNormal=resolution;
        }
    }
    if(p.at("motion")=="stokes" || p.at("motion")=="schillerNaumann") {
        if(!p.contains("diameter") || p.contains("density")==p.contains("material"))
            throw std::invalid_argument("Sphere motion needs a diameter and either density or one phase material");
        if(p.contains("material") && p.at("material")!="gas" && p.at("material")!="liquid")
            throw std::invalid_argument("particles.material needs the gas or liquid phase of the active mixture");
        const double diameter=finiteNumber(p.at("diameter"),"particle diameter");
        const double density=p.contains("density")?finiteNumber(p.at("density"),"particle density"):
            p.at("material")=="gas"?phases->gas.rho:phases->liquid.rho;
        if(diameter<=0. || density<=0.)
            throw std::invalid_argument("Particle diameter and density must be positive");
        data->sphere=FDM::ParticleInput::Sphere{diameter,density};
        if(p.at("motion")=="schillerNaumann")data->sphere->drag=FDM::ParticleInput::Sphere::Drag::SchillerNaumann;
    } else if(p.at("motion")!="tracer" || p.contains("diameter") || p.contains("density") || p.contains("material"))
        throw std::invalid_argument("Use stokes or schillerNaumann with sphere properties or tracer without material properties");
    if(p.contains("fluidInertia")) {
        const auto& force=p.at("fluidInertia");
        Model::Schema{{{"enabled","boolean"},{"addedMassCoefficient","number"}},false}.validate(force,"particles.fluidInertia");
        if(force.value("enabled",true)) {
            if(!data->sphere || !force.contains("addedMassCoefficient"))
                throw std::invalid_argument("particles.fluidInertia needs an inertial sphere and addedMassCoefficient");
            const double cv=finiteNumber(force.at("addedMassCoefficient"),"particles.fluidInertia.addedMassCoefficient");
            if(cv<0.)throw std::invalid_argument("A sphere requires nonnegative addedMassCoefficient");
            if(!method.contains("materialDerivative") || method.at("materialDerivative")!="advectedSample")
                throw std::invalid_argument("fluidInertia needs numerics.particles.materialDerivative: advectedSample");
            data->addedMassCoefficient=cv;
        }
    } else if(method.contains("materialDerivative"))
        throw std::invalid_argument("Particle materialDerivative needs a registered fluidInertia force");
    if(method.contains("stokesResponse")) {
        if(!data->sphere)throw std::invalid_argument("stokesResponse needs an inertial sphere velocity equation");
        const auto& response=method.at("stokesResponse");
        if(response=="frozenExponential") {
            if(data->addedMassCoefficient)
                throw std::invalid_argument("frozenExponential needs steady forcing at the old position; advectedSample uses the projected endpoint velocity");
            data->response=FDM::ParticleInput::Response::FrozenExponential;
        } else if(response=="coupledImplicit")data->response=FDM::ParticleInput::Response::CoupledImplicit;
        else if(response!="oldSample")
            throw std::invalid_argument("numerics.particles.stokesResponse needs oldSample, frozenExponential or coupledImplicit");
    }
    const auto coupling=p.value("coupling",std::string("oneWay"));
    const bool displacement=coupling=="displacedVolume";
    const std::string countKey=spatial?"particlesPerParcel":"particlesPerMetre";
    if(p.contains(spatial?"particlesPerMetre":"particlesPerParcel"))
        throw std::invalid_argument("The active carrier requires "+countKey+" for two-way loading");
    if(displacement || coupling=="dragReaction") {
        if(data->addedMassCoefficient)
            throw std::invalid_argument("Two-way feedback uses old forces before projection; fluidInertia needs projected carrier acceleration and its matching reaction");
        if(!data->sphere || !p.contains(countKey))
            throw std::invalid_argument("Two-way feedback requires inertial spheres and "+countKey);
        const double count=finiteNumber(p.at(countKey),countKey);
        if(count<=0.)throw std::invalid_argument("Two-way feedback requires positive "+countKey);
        data->representativeCount=count;
    } else if(coupling!="oneWay" || p.contains(countKey))
        throw std::invalid_argument("Select oneWay without loading or a supported feedback with "+countKey);
    if(data->response==FDM::ParticleInput::Response::CoupledImplicit) {
        if(!data->representativeCount)
            throw std::invalid_argument("coupledImplicit particle exchange needs dragReaction or displacedVolume and "+countKey);
        if(method.contains("dragSolver")) {
            const auto& solver=method.at("dragSolver");
            Model::Schema{{{"relativeTolerance","number"},{"maxIterations","integer"}},false}.validate(solver,"numerics.particles.dragSolver");
            if(solver.contains("relativeTolerance"))
                data->dragTolerance=finiteNumber(solver.at("relativeTolerance"),"particles.dragSolver.relativeTolerance");
            if(!(data->dragTolerance>0. && data->dragTolerance<1.))
                throw std::invalid_argument("particles.dragSolver.relativeTolerance must be in (0,1)");
            if(solver.contains("maxIterations")) {
                const double iterations=finiteNumber(solver.at("maxIterations"),"particles.dragSolver.maxIterations");
                if(iterations<1. || iterations>std::numeric_limits<int>::max())
                    throw std::invalid_argument("particles.dragSolver.maxIterations must be a positive representable integer");
                data->dragIterations=int(iterations);
            }
        }
    } else if(method.contains("dragSolver"))
        throw std::invalid_argument("numerics.particles.dragSolver requires stokesResponse: coupledImplicit");
    if(method.contains("driftVelocity")) {
        if(data->response!=FDM::ParticleInput::Response::CoupledImplicit)
            throw std::invalid_argument("numerics.particles.driftVelocity selects stepStart or implicitEnd only for stokesResponse: coupledImplicit");
        const auto& drift=method.at("driftVelocity");
        if(drift=="implicitEnd")data->driftVelocity=FDM::ParticleInput::DriftVelocity::ImplicitEnd;
        else if(drift!="stepStart")
            throw std::invalid_argument("numerics.particles.driftVelocity needs stepStart or implicitEnd");
    }
    if(method.contains("dragBound")) {
        if(!data->representativeCount || data->response!=FDM::ParticleInput::Response::FrozenExponential)
            throw std::invalid_argument("numerics.particles.dragBound needs frozenExponential and a two-way drag reaction");
        const auto& bound=method.at("dragBound");
        if(bound=="energyStable")data->dragBound=FDM::ParticleInput::DragBound::EnergyStable;
        else if(bound!="nonOscillatory")
            throw std::invalid_argument("numerics.particles.dragBound needs nonOscillatory or energyStable");
    }
    if(method.contains("projectionBound")) {
        if(!displacement || data->response==FDM::ParticleInput::Response::OldSample)
            throw std::invalid_argument("numerics.particles.projectionBound needs displacedVolume and frozenExponential or coupledImplicit");
        const auto& bound=method.at("projectionBound");
        if(bound=="longitudinal")data->projectionBound=FDM::ParticleInput::ProjectionBound::Longitudinal;
        else if(bound!="none")
            throw std::invalid_argument("numerics.particles.projectionBound needs none or longitudinal");
    }
    if(displacement) {
        const std::string transport=quadratic?"splitQuadraticSpline":spatial?"splitTrilinear":"splitBilinear";
        if(!p.contains("maximumFraction") || !method.contains("volumeTransport") || method.at("volumeTransport")!=transport)
            throw std::invalid_argument("displacedVolume needs maximumFraction and matching volumeTransport: "+transport);
        const double cap=finiteNumber(p.at("maximumFraction"),"particles.maximumFraction");
        if(!(cap>0. && cap<1.))throw std::invalid_argument("particles.maximumFraction must lie in (0,1) to bound the available carrier mass");
        data->maximumFraction=cap;
        const std::string opening=method.value("faceOccupancy",quadratic?"cumulativeDerivative":"cellInterpolation");
        if(opening=="cumulativeDerivative")
            data->faceOccupancy=FDM::ParticleInput::FaceOccupancy::CumulativeDerivative;
        else if(opening=="cellMoments")
            data->faceOccupancy=FDM::ParticleInput::FaceOccupancy::CellMoments;
        else if(opening!="cellInterpolation" || quadratic)
            throw std::invalid_argument("numerics.particles.faceOccupancy requires cumulativeDerivative or cellMoments, with cellInterpolation also available for a linear hat");
    } else if(p.contains("maximumFraction") || method.contains("volumeTransport") || method.contains("faceOccupancy"))
        throw std::invalid_argument("Particle maximumFraction, volumeTransport and faceOccupancy require coupling: displacedVolume");
    if(p.contains("faceSamples")) {
        const auto& samples=p.at("faceSamples");
        Model::Schema{{{"enabled","boolean"},{"intervalSteps","number"}},false}.validate(samples,"particles.faceSamples");
        if(samples.value("enabled",true)) {
            if(!displacement || !samples.contains("intervalSteps"))
                throw std::invalid_argument("particles.faceSamples needs displacedVolume and a sampling intervalSteps");
            const double interval=finiteNumber(samples.at("intervalSteps"),"particles.faceSamples.intervalSteps");
            if(interval<1. || interval>std::numeric_limits<int>::max() || interval!=std::floor(interval))
                throw std::invalid_argument("particles.faceSamples.intervalSteps needs a positive integer");
            data->faceSampleInterval=int(interval);
        }
    }
    if(p.contains("gasTransfer")) {
        const auto& exchange=p.at("gasTransfer");
        Model::Schema{{{"enabled","boolean"},{"captureTime","number"},{"capturePeriod","number"},{"captureIntervalSteps","integer"},{"captureCells","number"},
                       {"captureGapCells","number"},{"captureMaxFraction","number"},{"releaseTime","number"},
                       {"captureMaxDiameterCells","number"},{"releaseMinDiameterCells","number"},
                       {"releaseGapCells","number"},{"releaseMinFraction","number"},{"wallSupport","string"},{"liquidGuard","string"}},false}
            .validate(exchange,"particles.gasTransfer");
        if(exchange.value("enabled",true)) {
            if(!displacement || !p.contains("material") || p.at("material")!="gas")
                throw std::invalid_argument("Gas transfer needs material: gas and displacedVolume for physical gas inventory, momentum and capacity");
            if(!method.contains("gasMapping") || method.at("gasMapping")!=(quadratic?"splineQuadrature":"cellQuadrature"))
                throw std::invalid_argument("Gas transfer needs cellQuadrature for a linear tensor shape or splineQuadrature for splitQuadraticSpline");
            if(phases->resolvedParcels)
                throw std::invalid_argument("Gas transfer cannot update a separate co-moving parcel inventory without splitting its swept lineage");
            auto& policy=data->gasTransfer.emplace();
            if(method.contains("releaseReconstruction")) {
                const auto& shape=method.at("releaseReconstruction");
                if(shape=="supportDisk")
                    policy.releaseReconstruction=FDM::ParticleInput::GasTransfer::ReleaseReconstruction::SupportDisk;
                else if(shape=="supportSphere") {
                    if(!spatial)throw std::invalid_argument("supportSphere needs a spatial volume and six-connected point supports");
                    policy.releaseReconstruction=FDM::ParticleInput::GasTransfer::ReleaseReconstruction::SupportSphere;
                } else if(shape!="deposition")
                    throw std::invalid_argument("particles.releaseReconstruction expects deposition, supportDisk or supportSphere");
            }
            if(method.contains("releaseGrouping")) {
                if(!policy.supportSphere() && !policy.supportDisk())
                    throw std::invalid_argument("particles.releaseGrouping requires supportDisk or supportSphere");
                const auto& grouping=method.at("releaseGrouping");
                if(grouping=="capturedComponent")policy.byCapture=true;
                else if(grouping!="positiveSupport")
                    throw std::invalid_argument("particles.releaseGrouping expects positiveSupport or capturedComponent");
            }
            if(method.contains("releasePairing")) {
                if(!policy.supportDisk() && !policy.supportSphere())
                    throw std::invalid_argument("particles.releasePairing requires supportDisk or supportSphere to define the exchanged volumes");
                const auto& pairing=method.at("releasePairing");
                if(policy.supportSphere() && pairing!="pooled")
                    throw std::invalid_argument("supportSphere needs pooled gas and liquid volume donors");
                if(pairing=="symmetricNearest")policy.symmetricPairing=true;
                else if(pairing!="pooled")
                    throw std::invalid_argument("particles.releasePairing expects pooled or symmetricNearest");
            }
            const bool once=exchange.contains("captureTime"),byTime=exchange.contains("capturePeriod");
            const int schedules=int(once)+int(byTime)+int(exchange.contains("captureIntervalSteps"));
            if(schedules>1 || (schedules==1)!=exchange.contains("captureCells") ||
               (!schedules && (exchange.contains("captureGapCells") || exchange.contains("captureMaxFraction") ||
                                exchange.contains("captureMaxDiameterCells"))))
                throw std::invalid_argument("Gas capture needs captureCells and exactly one of captureTime [s], capturePeriod [s] or captureIntervalSteps. captureGapCells, captureMaxFraction and captureMaxDiameterCells only apply to capture");
            if(method.contains("captureConnectivity")) {
                if(!schedules)throw std::invalid_argument("particles.captureConnectivity requires a gas capture schedule");
                const auto& rule=method.at("captureConnectivity");
                if(rule=="plicAperture")policy.captureByAperture=true;
                else if(rule!="positiveCells")
                    throw std::invalid_argument("particles.captureConnectivity expects positiveCells or plicAperture");
            }
            const auto groupDiameter=[&](const char* key)->std::optional<double> {
                if(!exchange.contains(key))return {};
                const auto path=std::string("gasTransfer.")+key;
                const double value=finiteNumber(exchange.at(key),path);
                if(!(value>0.))throw std::invalid_argument(path+" must be a positive equivalent diameter in units of h");
                return value;
            };
            policy.captureMaxDiameterCells=groupDiameter("captureMaxDiameterCells");
            policy.releaseMinDiameterCells=groupDiameter("releaseMinDiameterCells");
            if(policy.captureMaxDiameterCells && policy.releaseMinDiameterCells &&
               *policy.captureMaxDiameterCells>=*policy.releaseMinDiameterCells)
                throw std::invalid_argument("gasTransfer needs captureMaxDiameterCells < releaseMinDiameterCells for diameter hysteresis");
            if(schedules) {
                const auto positiveCount=[&](const char* key) {
                    const auto path=std::string("gasTransfer.")+key;
                    const double number=finiteNumber(exchange.at(key),path);
                    if(number<1. || number>std::numeric_limits<int>::max() || number!=std::floor(number))
                        throw std::invalid_argument(path+" needs a positive integer");
                    return static_cast<int>(number);
                };
                policy.captureCells=positiveCount("captureCells");
                if(once) {
                    const double time=finiteNumber(exchange.at("captureTime"),"gasTransfer.captureTime");
                    if(time<0.)throw std::invalid_argument("Gas capture needs a nonnegative time");
                    policy.captureTime=time;
                } else if(byTime) {
                    const double period=finiteNumber(exchange.at("capturePeriod"),"gasTransfer.capturePeriod");
                    if(!(period>0.))throw std::invalid_argument("gasTransfer.capturePeriod must be positive [s]");
                    policy.capturePeriod=period;
                } else policy.captureIntervalSteps=positiveCount("captureIntervalSteps");
                if(exchange.contains("captureGapCells")) {
                    const double gap=finiteNumber(exchange.at("captureGapCells"),"gasTransfer.captureGapCells");
                    if(gap<0.)throw std::invalid_argument("Particle captureGapCells must be nonnegative, in units of grid spacing");
                    policy.captureGapCells=gap;
                }
            }
            if(exchange.contains("releaseTime")) {
                const double time=finiteNumber(exchange.at("releaseTime"),"gasTransfer.releaseTime");
                if(time<0. || (policy.captureTime && time==*policy.captureTime))
                    throw std::invalid_argument("Gas release needs a nonnegative time different from configured capture");
                policy.releaseTime=time;
            }
            if(exchange.contains("releaseGapCells")) {
                const double gap=finiteNumber(exchange.at("releaseGapCells"),"gasTransfer.releaseGapCells");
                if(gap<0.)throw std::invalid_argument("Particle releaseGapCells must be nonnegative, in units of the grid spacing");
                policy.releaseGapCells=gap;
            }
            const auto fraction=[&](const char* key) {
                const auto path=std::string("gasTransfer.")+key;
                const double value=finiteNumber(exchange.at(key),path);
                if(!(value>0. && value<=*data->maximumFraction))
                    throw std::invalid_argument(path+" must lie in (0, particles.maximumFraction]");
                return value;
            };
            if(exchange.contains("captureMaxFraction"))policy.captureMaxFraction=fraction("captureMaxFraction");
            if(exchange.contains("releaseMinFraction"))policy.releaseMinFraction=fraction("releaseMinFraction");
            if(exchange.contains("wallSupport")) {
                const auto& wall=exchange.at("wallSupport");
                if(wall=="resolved")policy.resolveAtWall=true;
                else if(wall!="unrestricted")throw std::invalid_argument("gasTransfer.wallSupport needs resolved or unrestricted");
            }
            if(exchange.contains("liquidGuard")) {
                const auto& guard=exchange.at("liquidGuard");
                using Guard=FDM::ParticleInput::GasTransfer::LiquidGuard;
                if(guard=="transportStencil")policy.liquidGuard=Guard::TransportStencil;
                else if(guard=="splitSweep")policy.liquidGuard=Guard::SplitSweep;
                else if(guard=="twoSweepCapture") {
                    if(!schedules)throw std::invalid_argument("twoSweepCapture needs a gas capture schedule");
                    policy.liquidGuard=Guard::TwoSweepCapture;
                } else if(guard!="none")throw std::invalid_argument("gasTransfer.liquidGuard needs transportStencil, splitSweep, twoSweepCapture or none");
            }
            if(!policy.captureCells && !policy.releaseTime && !policy.releaseGapCells &&
               !policy.releaseMinFraction && !policy.releaseMinDiameterCells && !policy.resolveAtWall && !policy.separateSweeps())
                throw std::invalid_argument("Active particle gas transfer needs a capture or a release event");
        }
    } else if(method.contains("gasMapping") || method.contains("captureConnectivity"))
        throw std::invalid_argument("gasMapping and captureConnectivity require a declared particles.gasTransfer constraint");
    if(!p.contains("gasTransfer") && (method.contains("releaseReconstruction") || method.contains("releasePairing") || method.contains("releaseGrouping")))
        throw std::invalid_argument("Particle release reconstruction, grouping or pairing needs a gas transfer constraint");
    if(p.contains("coalescence")) {
        const auto& merge=p.at("coalescence");
        Model::Schema{{{"enabled","boolean"},{"type","string"}},false}.validate(merge,"particles.coalescence");
        if(merge.value("enabled",true)) {
            if(!merge.contains("type") || merge.at("type")!="binarySticking")
                throw std::invalid_argument("Active particles.coalescence requires type: binarySticking");
            if(!displacement)
                throw std::invalid_argument("binarySticking requires displacedVolume to route each parent's volume to the merged centroid");
            if(data->endDrift())
                throw std::invalid_argument("driftVelocity: implicitEnd bounds X + dt V_end, but binarySticking relocates both parents to a common centroid without a matching sweep bound");
            if(data->gasTransfer && data->gasTransfer->byCapture)
                throw std::invalid_argument("capturedComponent cannot retain distinct initial origins through binarySticking");
            if(data->gasTransfer && data->gasTransfer->captureCells)
                throw std::invalid_argument("binarySticking needs equal sphere counts per parcel; capture creates variable-weight quadrature points");
            using Detection=FDM::ParticleInput::Detection;
            const auto detection=method.value("collisionDetection",std::string{});
            if(detection=="sweptChord")data->binarySticking=Detection::SweptChord;
            else if(detection=="frozenEntry") {
                if(data->response!=FDM::ParticleInput::Response::FrozenExponential)
                    throw std::invalid_argument("frozenEntry needs the same frozenExponential response in particle motion, impulse and entry search");
                data->binarySticking=Detection::FrozenEntry;
            } else throw std::invalid_argument("binarySticking needs numerics.particles.collisionDetection: sweptChord or frozenEntry");
        }
    } else if(method.contains("collisionDetection"))
        throw std::invalid_argument("Particle collisionDetection requires a coalescence model");
    if(method.contains("displacementBound")) {
        if(!displacement)
            throw std::invalid_argument("numerics.particles.displacementBound requires displacedVolume");
        const auto& bound=method.at("displacementBound");
        if(bound=="localSupport") {
            if(data->binarySticking)
                throw std::invalid_argument("localSupport bounds ordinary particle drift, not a binarySticking centroid relocation");
            data->localDisplacementBound=true;
        } else if(bound!="globalPopulation")
            throw std::invalid_argument("particles.displacementBound needs globalPopulation or localSupport");
    }
    if(spatial && data->maximumFraction) {
        if(data->gasTransfer) {
            const auto& g=*data->gasTransfer;
            if(data->quadratic() || g.supportDisk())
                throw std::invalid_argument("3D gasTransfer needs trilinear cellQuadrature with deposition or supportSphere. Spline capture needs liquid remapping and supportDisk is planar");
            if(g.separateSweeps())
                throw std::invalid_argument("3D gasTransfer liquidGuard needs swept reach over the spatial phase and particle stencils. Select a finite PLIC gap or an endpoint schedule");
        }
        if(data->faceSampleInterval)
            throw std::invalid_argument("3D faceSamples requires the spatial occupied face observer");
        if(data->localDisplacementBound)
            throw std::invalid_argument("3D localSupport requires a 3x3x3 swept loading bound");
    }
    const double interval=finiteNumber(p.at("intervalSteps"),"particles.intervalSteps");
    if(interval<1. || interval>std::numeric_limits<int>::max())
        throw std::invalid_argument("particles.intervalSteps requires a positive integer step count");
    data->intervalSteps=int(interval);
    const auto& seeds=p.at("initial");
    if((seeds.empty() && !(data->gasTransfer && data->gasTransfer->captureCells)) ||
       seeds.size()>std::size_t(std::numeric_limits<int>::max()))
        throw std::invalid_argument("Particle seeds must fit the supported record count and may be empty only with gas capture");
    std::set<std::int64_t> ids;
    for(const auto& seed:seeds) {
        Model::Schema{{{"id","integer",true},{"position","array",true},
                       {"velocity","array",bool(data->sphere)}},false}.validate(seed,"particle seed");
        const auto& id=seed.at("id");
        const auto& x=seed.at("position");
        if((id.is_number_unsigned() && id.get<std::uint64_t>()>std::uint64_t(std::numeric_limits<std::int64_t>::max()))
            || id.get<std::int64_t>()<0 || !ids.insert(id.get<std::int64_t>()).second)
            throw std::invalid_argument("Every particle needs a distinct nonnegative int64 id");
        if(x.size()!=(spatial?3u:2u))
            throw std::invalid_argument(spatial?"Spatial particles require [x,y,z] positions":"Planar particles require [x,y] positions");
        FDM::ParticleInput::Seed initial{id.get<std::int64_t>(),{finiteNumber(x[0],"particle x"),finiteNumber(x[1],"particle y")}};
        if(spatial)initial.position[2]=finiteNumber(x[2],"particle z");
        if(data->sphere) {
            initial.velocity=cartesian(seed.at("velocity"),"initial particle velocity");
            if(!spatial && initial.velocity[2]!=0.)
                throw std::invalid_argument("Planar particles need an [Ux,Uy,0] velocity");
        }
        else if(seed.contains("velocity"))throw std::invalid_argument("Tracer velocity comes from U at its initial position");
        data->initial.push_back(initial);
    }
    return data;
}

Patch patch(const P& u,const P& p,const P& a,const std::string& side) {
    Patch b{};
    const auto law=u.at("type").get<std::string>();
    const auto pressure=p.at("type").get<std::string>();
    const auto fraction=a.at("type").get<std::string>();
    const auto error="Incompatible U/p/alpha conditions at "+side+": ";
    const auto onlyType=Model::Schema{{{"type","string",true}},false};
    const auto withValue=Model::Schema{{{"type","string",true},{"value","number",true}},false};
    if(law=="zeroGradient" || law=="pressureInletOutletVelocity") {
        onlyType.validate(u,side);
        if(law=="pressureInletOutletVelocity")b.openVelocity=Patch::OpenVelocity::PressureInletOutlet;
        if(pressure!="fixedValue" && pressure!="totalPressureRgh")
            throw std::invalid_argument(error+"open velocity needs fixedValue or totalPressureRgh");
        withValue.validate(p,side);
        b.kind=pressure=="fixedValue"?Patch::Kind::Pressure:Patch::Kind::TotalReducedPressure;
        b.pressure=finiteNumber(p.at("value"),side);
        if(fraction!="inletOutlet")throw std::invalid_argument(error+"specify inletOutlet gas fraction on backflow");
    } else {
        onlyType.validate(p,side);
        if(pressure!="zeroGradient")throw std::invalid_argument(error+"use homogeneous pressure correction at prescribed flux");
        if(law=="noSlip" || law=="slip") {
            onlyType.validate(u,side);
            b.kind=law=="noSlip"?Patch::Kind::NoSlip:Patch::Kind::Slip;
            if(fraction!="contactAngle")throw std::invalid_argument(error+"wall requires alpha.contactAngle");
            Model::Schema{{{"type","string",true},{"liquidDegrees","number",true}},false}.validate(a,side);
            b.liquidAngle=finiteNumber(a.at("liquidDegrees"),side);
            if(b.liquidAngle<0 || b.liquidAngle>180)throw std::invalid_argument(error+"liquidDegrees must be in [0,180]");
            return b;
        }
        if(fraction!="fixedValue")throw std::invalid_argument(error+"inflow needs fixedValue composition");
        b.kind=Patch::Kind::Velocity;
        if(law=="faradaicInlet") {
            Model::Schema{{{"type","string",true},{"reaction","string",true},{"gasMassPerCharge","number"},
                           {"stoichiometry","object"},{"current","string"},{"surfaceStorage","object"}},false}.validate(u,side+".U");
            const auto& reaction=u.at("reaction");
            if(reaction!="anodic" && reaction!="cathodic")
                throw std::invalid_argument(error+"faradaicInlet needs anodic or cathodic reaction");
            if(u.contains("gasMassPerCharge")==u.contains("stoichiometry"))
                throw std::invalid_argument(error+"faradaicInlet needs exactly one of gasMassPerCharge or stoichiometry");
            Patch::FaradaicInlet inlet;
            if(u.contains("stoichiometry")) {
                const auto& material=u.at("stoichiometry");
                const auto where=side+".U.stoichiometry";
                Model::Schema{{{"molarMass","number",true},{"electrons","number",true},
                               {"currentEfficiency","number",true},{"faradayConstant","number",true}},false}.validate(material,where);
                const auto read=[&](const char* key){return finiteNumber(material.at(key),where+"."+key);};
                const Patch::FaradaicInlet::Stoichiometry v{read("molarMass"),read("electrons"),
                    read("currentEfficiency"),read("faradayConstant")};
                if(!(v.molarMass>0. && v.electrons>0. && v.currentEfficiency>0. && v.currentEfficiency<=1. && v.faradayConstant>0.))
                    throw std::invalid_argument(where+" needs positive molarMass [kg/mol], electrons, faradayConstant [C/mol] and currentEfficiency in (0,1]");
                inlet.yield=v;
            } else {
                const double amount=finiteNumber(u.at("gasMassPerCharge"),side+".U.gasMassPerCharge");
                if(!(amount>0.))throw std::invalid_argument(error+"faradaicInlet needs positive gasMassPerCharge [kg/C]");
                inlet.yield=amount;
            }
            if(u.contains("surfaceStorage")) {
                const auto& layer=u.at("surfaceStorage");
                const auto where=side+".U.surfaceStorage";
                Model::Schema{{{"enabled","boolean"},{"type","string"},{"residenceTime","number"},
                               {"initialMassPerArea","number"}},false}.validate(layer,where);
                if(layer.value("enabled",true)) {
                    if(layer.value("type","")!="firstOrder" || !layer.contains("residenceTime") || !layer.contains("initialMassPerArea"))
                        throw std::invalid_argument(where+" needs type firstOrder, residenceTime [s] and initialMassPerArea [kg/m^2]");
                    const double time=finiteNumber(layer.at("residenceTime"),where+".residenceTime");
                    const double initial=finiteNumber(layer.at("initialMassPerArea"),where+".initialMassPerArea");
                    if(!(time>0. && initial>=0.))
                        throw std::invalid_argument(where+" needs positive residenceTime [s] and nonnegative initialMassPerArea [kg/m^2]");
                    inlet.storage=Patch::FaradaicInlet::SurfaceStorage{time,initial};
                }
            }
            const auto supply=u.value("current","prescribed");
            if(supply!="prescribed" && supply!="solved")
                throw std::invalid_argument(error+"faradaicInlet.current requires prescribed or solved");
            inlet.cathodic=reaction=="cathodic";
            inlet.solved=supply=="solved";
            b.faradaic=inlet;
        } else {
            if(law!="fixedValue")throw std::invalid_argument(error+"inflow needs fixedValue velocity or faradaicInlet");
            Model::Schema{{{"type","string",true},{"value","array",true}},false}.validate(u,side);
            b.velocity=cartesian(u.at("value"),side+".U");
        }
    }
    withValue.validate(a,side);
    b.gasFraction=finiteNumber(a.at("value"),side);
    if(b.gasFraction<0 || b.gasFraction>1)throw std::invalid_argument(error+"alpha is a gas volume fraction");
    return b;
}

const Model::FieldDescriptor& volumeField(const NativeCaseSections& sections,const std::string& key) {
    const auto* f=sections.field(key);
    if(!f || f->initial.is_null() || !f->sets.empty() || f->boundaries.size()!=6)
        throw std::invalid_argument("Face projection needs initial data and exactly six registered patches for "+key);
    for(const auto& side:sides)if(!f->boundaries.contains(side))
        throw std::invalid_argument("Face projection needs "+key+"."+side);
    return *f;
}

const Model::FieldDescriptor& planarField(const NativeCaseSections& sections,const std::string& key) {
    const auto* f=&volumeField(sections,key);
    for(const char* end:{"front","back"}) {
        if(f->boundaries.at(end).at("type")!="empty" || f->boundaries.at(end).size()!=1)
            throw std::invalid_argument("Expected empty "+key+" at "+end);
    }
    return *f;
}

// 热边界与流动共用物理面。压力开口必须给出回流温度，不能把绝热当作未知入口焓的补值。
void readThermal(InputData& data,const NativeCaseSections& sections,const CaseConfig& config,const P& input) {
    using Heat=InputData::Thermal;
    Model::Schema{{{"enabled","boolean"},{"heatCapacity","object"},{"conductivity","object"},
                   {"jouleHeating","object"}},false}.validate(input,"multiPhase.thermal");
    if(!input.value("enabled",true))return;
    const bool displaced=config.particles && config.particles->maximumFraction;
    auto& t=data.thermal.emplace();
    const auto positive=[](const P& raw,const std::string& path){
        const double value=finiteNumber(raw,path);
        if(value<=0.)throw std::invalid_argument(path+" must be positive");
        return value;
    };
    const auto pair=[&](const P& raw,const std::string& name){
        if(!raw.contains("liquid") || !raw.contains("gas"))
            throw std::invalid_argument(name+" requires both liquid and gas values");
        Heat::Properties values{positive(raw.at("liquid"),name+".liquid"),positive(raw.at("gas"),name+".gas"),{}};
        if(displaced && sections.particles->contains("material")) {
            // 交接只是同一种气体从欧拉相到点相的表示变化。不能再输入第二份比热或导热率。
            if(raw.contains("dispersed"))
                throw std::invalid_argument(name+".dispersed duplicates the gas or liquid property selected by particles.material");
            values.dispersed=sections.particles->at("material")=="gas"?values.gas:values.liquid;
        } else if(displaced) {
            if(!raw.contains("dispersed"))
                throw std::invalid_argument(name+".dispersed is required for displacedVolume particles with independent density");
            values.dispersed=positive(raw.at("dispersed"),name+".dispersed");
        } else if(raw.contains("dispersed"))
            throw std::invalid_argument(name+".dispersed requires a displacedVolume particle flux and occupancy");
        return values;
    };
    if(!input.contains("heatCapacity"))
        throw std::invalid_argument("multiPhase.thermal needs heatCapacity for each phase in J/(kg K)");
    const auto& cp=input.at("heatCapacity");
    Model::Schema{{{"liquid","number",true},{"gas","number",true},{"dispersed","number"}},false}.validate(cp,"thermal.heatCapacity");
    t.heatCapacity=pair(cp,"thermal.heatCapacity");
    if(displaced) {
        const double capacity=t.heatCapacity.dispersed.value()*config.particles->sphere->density;
        if(!(capacity>0. && std::isfinite(capacity)))
            throw std::invalid_argument("Unrepresentable volumetric heat capacity for displaced particles");
    }
    for(double c:{t.heatCapacity.liquid*data.liquid.rho,t.heatCapacity.gas*data.gas.rho})
        if(!(c>0. && std::isfinite(c)))throw std::invalid_argument("Unrepresentable volumetric heat capacity rho cp");
    if(input.contains("conductivity")) {
        const auto& k=input.at("conductivity");
        Model::Schema{{{"enabled","boolean"},{"liquid","number"},{"gas","number"},{"dispersed","number"}},false}.validate(k,"thermal.conductivity");
        if(k.value("enabled",true))t.conductivity=pair(k,"thermal.conductivity");
    }
    if(input.contains("jouleHeating")) {
        const auto& q=input.at("jouleHeating");
        Model::Schema{{{"enabled","boolean"}},false}.validate(q,"thermal.jouleHeating");
        t.jouleHeating=q.value("enabled",true);
        if(t.jouleHeating && !config.electric && !config.axialMagnetics)
            throw std::invalid_argument("thermal.jouleHeating needs accepted current from electromagnetics or axialMagnetics");
    }
    const auto& field=data.spatial()?volumeField(sections,"T"):planarField(sections,"T");
    t.initial=positive(field.initial,"initial T [K]");
    for(std::size_t i=0;i<data.boundary.size();++i) {
        const auto& bc=field.boundaries.at(sides[i]);
        const auto where="T."+sides[i];
        const auto kind=data.boundary[i].kind;
        const bool wall=kind==Patch::Kind::NoSlip || kind==Patch::Kind::Slip;
        const bool open=kind==Patch::Kind::Pressure || kind==Patch::Kind::TotalReducedPressure;
        if(wall && bc.at("type")=="adiabatic") {
            Model::Schema{{{"type","string",true}},false}.validate(bc,where);
            continue;
        }
        const std::string required=open?"inletOutlet":"fixedValue";
        if(bc.at("type")!=required)
            throw std::invalid_argument(where+" requires "+required+" [K]"+(wall?" or adiabatic":" for incoming enthalpy"));
        if(wall && !t.conductivity)
            throw std::invalid_argument(where+" fixed wall temperature requires thermal.conductivity");
        Model::Schema{{{"type","string",true},{"value","number",true}},false}.validate(bc,where);
        t.boundary[i]=positive(bc.at("value"),where+" [K]");
    }
}

template<class Input>
void phaseConductivity(const P& sigma,Input& data,const FDM::ParticleInput* cloud,const std::string& model) {
    Model::Schema{{{"liquid","number",true},{"gas","number",true},{"dispersed","number"}},false}
        .validate(sigma,model+".conductivity");
    data.liquid=finiteNumber(sigma.at("liquid"),"liquid conductivity");
    data.gas=finiteNumber(sigma.at("gas"),"gas conductivity");
    if(data.liquid<0. || data.gas<0.)throw std::invalid_argument(model+" needs nonnegative conductivity [S/m]");
    if(cloud && cloud->maximumFraction) {
        if(!sigma.contains("dispersed"))
            throw std::invalid_argument("Displaced volume requires an explicit effective conductivity.dispersed [S/m] for the particle fraction");
        data.dispersed=finiteNumber(sigma.at("dispersed"),"dispersed conductivity");
        if(*data.dispersed<0. || (cloud->gasTransfer && *data.dispersed!=data.gas))
            throw std::invalid_argument("Dispersed conductivity must be nonnegative and agree with the gas conductivity during gas transfer");
    } else if(sigma.contains("dispersed"))
        throw std::invalid_argument("Dispersed conductivity needs a particle volume fraction");
}

// 轴向电流不要求逐格除以电导率。零电导区域仍解磁矢势，Jz 和焦耳热由本构关系严格为零。
std::shared_ptr<const FDM::AxialMagneticsInput> axialMagnetics(
        const NativeCaseSections& sections,bool planar,const FDM::ParticleInput* cloud) {
    if(!sections.axialMagnetics || !sections.axialMagnetics->value("enabled",true))return {};
    if(!planar)throw std::invalid_argument("axialMagnetics needs the planar phase fractions and carrier momentum");
    if(sections.electromagnetics && sections.electromagnetics->value("enabled",true))
        throw std::invalid_argument("Simultaneous planar and axial current models produce (Jx By - Jy Bx) in z, requiring an axial momentum equation");
    const auto& m=*sections.axialMagnetics;
    if(!m.contains("electricFieldZ") || !m.contains("permeability") || !m.contains("conductivity"))
        throw std::invalid_argument("axialMagnetics needs electricFieldZ [V/m], permeability [H/m] and conductivity [S/m]");
    auto data=std::make_shared<FDM::AxialMagneticsInput>();
    data->electricFieldZ=finiteNumber(m.at("electricFieldZ"),"axialMagnetics.electricFieldZ");
    data->permeability=finiteNumber(m.at("permeability"),"axialMagnetics.permeability");
    if(data->permeability<=0.)throw std::invalid_argument("axialMagnetics requires a positive constant permeability");
    phaseConductivity(m.at("conductivity"),*data,cloud,"axialMagnetics");
    const auto& field=planarField(sections,"magneticPotentialZ");
    data->initial=finiteNumber(field.initial,"initial magneticPotentialZ");
    bool fixed=false;
    for(int i=0;i<4;++i) {
        const auto& bc=field.boundaries.at(sides[i]);
        const auto path="magneticPotentialZ."+sides[i];
        if(bc.at("type")=="zeroGradient") {
            Model::Schema{{{"type","string",true}},false}.validate(bc,path);
        } else if(bc.at("type")=="fixedValue") {
            Model::Schema{{{"type","string",true},{"value","number",true}},false}.validate(bc,path);
            data->potential[i]=finiteNumber(bc.at("value"),path);
            fixed=true;
        } else throw std::invalid_argument(path+" needs fixedValue [T m] or zeroGradient for zero tangential B");
    }
    if(!fixed)throw std::invalid_argument("Axial Ampere balance needs a fixed magneticPotentialZ patch on each connected component");
    if(!sections.magneticLinear)throw std::invalid_argument("Missing linearSolvers.magneticPotentialZ");
    data->linear=*sections.magneticLinear;
    FDM::validateLinearSolverConfig(data->linear,"magneticPotentialZ");
    if(data->linear.preconditioner==FDM::LinearPreconditioner::KKTBlockSchur)
        throw std::invalid_argument("The scalar magnetic potential matrix has no constraint block for KKTBlockSchur");
    return data;
}

// 热边界按几何面定义，与电极位置独立。全绝热有热源时无稳态，零源时温度缺少定标。
FDM::ElectricInput::HeatConduction conductorHeat(const NativeCaseSections& sections,const P& options) {
    using Heat=FDM::ElectricInput::HeatConduction;
    if(!options.contains("thermalConductivity") || !sections.heatConductionLinear)
        throw std::invalid_argument("electromagnetics.heatConduction requires thermalConductivity [W/(m K)] and linearSolvers.T");
    const auto positive=[](const P& raw,const std::string& path){
        const double value=finiteNumber(raw,path);
        if(value<=0.)throw std::invalid_argument(path+" must be positive");
        return value;
    };
    Heat heat;
    heat.thermalConductivity=positive(options.at("thermalConductivity"),"heatConduction.thermalConductivity [W/(m K)]");
    const auto& t=volumeField(sections,"T");
    heat.initial=positive(t.initial,"initial conductor T [K]");
    bool anchored=false;
    for(std::size_t i=0;i<sides.size();++i) {
        const auto& bc=t.boundaries.at(sides[i]);
        const auto where="T."+sides[i];
        if(bc.at("type")=="adiabatic") {
            Model::Schema{{{"type","string",true}},false}.validate(bc,where);
            continue;
        }
        if(bc.at("type")=="fixedValue") {
            Model::Schema{{{"type","string",true},{"value","number",true}},false}.validate(bc,where);
            heat.boundary[i]=Heat::Bath{positive(bc.at("value"),where+".value [K]"),std::nullopt};
        } else if(bc.at("type")=="convective") {
            Model::Schema{{{"type","string",true},{"ambientTemperature","number",true},
                           {"heatTransferCoefficient","number",true}},false}.validate(bc,where);
            heat.boundary[i]=Heat::Bath{positive(bc.at("ambientTemperature"),where+".ambientTemperature [K]"),
                                       positive(bc.at("heatTransferCoefficient"),where+".heatTransferCoefficient [W/(m^2 K)]")};
        } else throw std::invalid_argument(where+" for a 3-D conductor requires fixedValue, adiabatic or convective");
        anchored=true;
    }
    if(!anchored)throw std::invalid_argument("Steady conductor T needs a fixedValue or convective face. All adiabatic faces cannot remove Joule heat or determine the zero-source temperature");
    heat.linear=*sections.heatConductionLinear;
    FDM::validateLinearSolverConfig(heat.linear,"T");
    if(heat.linear.preconditioner==FDM::LinearPreconditioner::KKTBlockSchur)
        throw std::invalid_argument("The scalar T conduction matrix has no constraint block for KKTBlockSchur");
    return heat;
}

// 电势边界独立于速度开口。绝缘约束的是总法向电流，动生电场存在时不等同于齐次势梯度。
std::shared_ptr<const FDM::ElectricInput> electric(const NativeCaseSections& sections,
                                                    const InputData* fluid,const FDM::ParticleInput* cloud) {
    const bool planar=fluid && !fluid->spatial();
    using Electric=FDM::ElectricInput;
    const auto& n=sections.numerics;
    if(!sections.electromagnetics) {
        if(n.contains("electric") || sections.algorithm.contains("electricReference"))
            throw std::invalid_argument("An electric discretization or potential reference needs a registered electromagnetics model");
        return {};
    }
    const auto& m=*sections.electromagnetics;
    if(!m.value("enabled",true))return {};
    if(!m.contains("ohmLaw") || !m.contains("conductivity") || !m.contains("magneticFluxDensity"))
        throw std::invalid_argument("Active electromagnetics needs ohmLaw, conductivity and magneticFluxDensity");
    auto data=std::make_shared<Electric>();
    if(m.at("ohmLaw")=="electrostatic")data->law=Electric::Law::Electrostatic;
    else if(m.at("ohmLaw")=="inductionless")data->law=Electric::Law::Inductionless;
    else throw std::invalid_argument("electromagnetics.ohmLaw needs electrostatic or inductionless");
    const auto vector=[](const P& raw,const std::string& key) {return cartesian(raw,"electromagnetics."+key);};
    const auto b=vector(m.at("magneticFluxDensity"),"magneticFluxDensity");
    const bool self=m.contains("selfField") && m.at("selfField").value("enabled",true);
    const bool heat=m.contains("heatConduction") && m.at("heatConduction").value("enabled",true);
    if(fluid && heat)
        throw std::invalid_argument("electromagnetics.heatConduction requires a prescribed 3-D conductor. Phase heat transport belongs to multiPhase.thermal");
    if(planar && self)
        throw std::invalid_argument("electromagnetics.selfField needs a 3-D current with six faces and three components of magneticVectorPotential");
    if(self) {
        const auto& options=m.at("selfField");
        if(!options.contains("permeability") || !sections.selfFieldLinear)
            throw std::invalid_argument("electromagnetics.selfField requires permeability [H/m] and linearSolvers.magneticVectorPotential");
        auto& field=data->selfField.emplace();
        const auto mode=options.value("coupling",std::string("oneWay"));
        if(mode=="totalField") {
            if(!fluid)throw std::invalid_argument("selfField.coupling totalField needs a 3-D fluid endpoint for the Lorentz force and any motional current");
            field.coupling=Electric::SelfField::Coupling::TotalField;
        } else if(mode!="oneWay")throw std::invalid_argument("selfField.coupling expects oneWay or totalField");
        field.permeability=finiteNumber(options.at("permeability"),"electromagnetics.selfField.permeability");
        if(!(field.permeability>0.))
            throw std::invalid_argument("electromagnetics.selfField requires positive constant permeability [H/m]");
        if(options.contains("staggeredSamples")) {
            const auto& samples=options.at("staggeredSamples");
            Model::Schema{{{"enabled","boolean"}},false}.validate(samples,"electromagnetics.selfField.staggeredSamples");
            field.staggeredSamples=samples.value("enabled",true);
        }
        const auto& a=volumeField(sections,"magneticVectorPotential");
        field.initial=vector(a.initial,"magneticVectorPotential");
        for(const auto& name:sides) {
            const auto& boundary=a.boundaries.at(name);
            Model::Schema{{{"type","string",true}},false}.validate(boundary,"magneticVectorPotential."+name);
            if(boundary.at("type")!="magneticInsulation")
                throw std::invalid_argument("magneticVectorPotential."+name+
                    " needs magneticInsulation for zero tangential A and zero normal derivative of normal A");
        }
        field.linear=*sections.selfFieldLinear;
        FDM::validateLinearSolverConfig(field.linear,"magneticVectorPotential");
        if(field.linear.preconditioner==FDM::LinearPreconditioner::KKTBlockSchur)
            throw std::invalid_argument("The scalar face-mean and half-difference operators have no constraint block for KKTBlockSchur");
    }
    const auto& material=m.at("conductivity");
    if(planar) {
        if(b[0]!=0. || b[1]!=0. || m.contains("prescribedVelocity"))
            throw std::invalid_argument("Planar current uses the carrier velocity and requires magneticFluxDensity: [0,0,Bz] in tesla");
        data->magneticZ=b[2];
        if(m.contains("magneticZGradient")) {
            const auto& gradient=m.at("magneticZGradient");
            if(gradient.size()!=2)
                throw std::invalid_argument("magneticZGradient requires [dBz/dx,dBz/dy] in T/m in physical coordinates");
            data->magneticZGradient=std::array<double,2>{finiteNumber(gradient[0],"dBz/dx"),finiteNumber(gradient[1],"dBz/dy")};
        }
        phaseConductivity(material,*data,cloud,"electromagnetics");
    } else if(fluid) {
        if(m.contains("magneticZGradient") || m.contains("prescribedVelocity"))
            throw std::invalid_argument("3D currentContinuity in a fluid needs a uniform imposed magneticFluxDensity and the evolving carrier velocity");
        data->spatialField=b;
        phaseConductivity(material,*data,cloud,"electromagnetics");
    } else {
        Model::Schema{{{"value","number",true},{"gradient","array"}},false}.validate(material,"electromagnetics.conductivity");
        if(m.contains("magneticZGradient"))
            throw std::invalid_argument("The prescribed 3-D conductor uses a uniform magneticFluxDensity vector. magneticZGradient belongs to planar Bz");
        auto& solid=data->conductor.emplace();
        solid.conductivity=finiteNumber(material.at("value"),"conductivity.value");
        if(material.contains("gradient"))solid.conductivityGradient=vector(material.at("gradient"),"conductivity.gradient");
        else if(solid.conductivity<=0.)throw std::invalid_argument("A uniform conductor needs positive electrical conductivity [S/m]");
        solid.magneticField=b;
        if(heat)solid.heatConduction=conductorHeat(sections,m.at("heatConduction"));
        if((data->law==Electric::Law::Inductionless)!=m.contains("prescribedVelocity"))
            throw std::invalid_argument("The 3-D inductionless law requires prescribedVelocity for U cross B. Omit it for electrostatic conduction");
        if(m.contains("prescribedVelocity"))solid.velocity=vector(m.at("prescribedVelocity"),"prescribedVelocity");
    }
    if(!n.contains("electric"))throw std::invalid_argument("Current continuity requires numerics.electric");
    const auto& method=n.at("electric");
    Model::Schema{{{"faceConductivity","string",true},{"currentToCell","string",true},
                   {"carrierVelocity","string"},{"floatingReference","string"},{"selfFieldIteration","object"},
                   {"electrodeIteration","object"}},false}.validate(method,"numerics.electric");
    const bool coupled=data->totalField() && data->law==Electric::Law::Inductionless;
    if(coupled!=method.contains("selfFieldIteration"))
        throw std::invalid_argument("numerics.electric.selfFieldIteration is required exactly for totalField with inductionless motion");
    const auto picard=[&](const std::string& key,const std::string& unit) {
        const auto& it=method.at(key);
        Model::Schema rules{{{"maxIterations","integer",true},{"relativeTolerance","number",true},
                             {"absoluteTolerance","number",true},{"relaxation","number"}},false};
        if(key=="electrodeIteration")rules.parameters.push_back({"relativeSupplyTolerance","number"});
        rules.validate(it,"numerics.electric."+key);
        Electric::Picard loop;
        const double count=finiteNumber(it.at("maxIterations"),key+".maxIterations");
        if(!(count>=1. && count<=std::numeric_limits<int>::max() && count==std::floor(count)))
            throw std::invalid_argument(key+".maxIterations must be a positive representable integer");
        loop.maxIterations=static_cast<int>(count);
        loop.relativeTolerance=finiteNumber(it.at("relativeTolerance"),key+".relativeTolerance");
        loop.absoluteTolerance=finiteNumber(it.at("absoluteTolerance"),key+".absoluteTolerance");
        if(it.contains("relaxation"))loop.relaxation=finiteNumber(it.at("relaxation"),key+".relaxation");
        if(!(loop.relativeTolerance>=0. && loop.relativeTolerance<1. && loop.absoluteTolerance>=0. &&
             (loop.relativeTolerance>0. || loop.absoluteTolerance>0.) && loop.relaxation>0. && loop.relaxation<=1.))
            throw std::invalid_argument(key+" requires relativeTolerance in [0,1), nonnegative absoluteTolerance ["+unit+"], a positive tolerance and relaxation in (0,1]");
        return loop;
    };
    if(coupled)data->selfField->iteration=picard("selfFieldIteration","T");
    const bool feed=fluid && fluid->hasCurrentFeedback() && data->law==Electric::Law::Inductionless;
    if(feed!=method.contains("electrodeIteration"))
        throw std::invalid_argument("numerics.electric.electrodeIteration is required exactly for direct faradaicInlet current: solved with motional EMF");
    if(feed) {
        data->electrodeIteration=picard("electrodeIteration","m/s");
        const auto& it=method.at("electrodeIteration");
        if(it.contains("relativeSupplyTolerance")) {
            const double value=finiteNumber(it.at("relativeSupplyTolerance"),"electrodeIteration.relativeSupplyTolerance");
            if(value<0. || value>=1.)
                throw std::invalid_argument("electrodeIteration.relativeSupplyTolerance must be in [0,1) for the local gas production rate");
            data->relativeSupplyTolerance=value;
        }
    }
    if(method.at("faceConductivity")!="harmonic" || method.at("currentToCell")!="halfFace")
        throw std::invalid_argument("Current continuity needs faceConductivity: harmonic and currentToCell: halfFace");
    // 平面旧算例沿用最小格号。空间绝缘相的平移会在外层产生极小的正导纳，默认按电流行定标。
    if(data->spatialField && data->insulatingPhase())
        data->floatingReference=Electric::FloatingReference::MaxDiagonal;
    if(method.contains("floatingReference")) {
        const auto& policy=method.at("floatingReference");
        if(policy=="maxDiagonal")data->floatingReference=Electric::FloatingReference::MaxDiagonal;
        else if(policy=="lowestCell")data->floatingReference=Electric::FloatingReference::LowestCell;
        else throw std::invalid_argument("numerics.electric.floatingReference requires lowestCell or maxDiagonal");
    }
    if(method.contains("carrierVelocity")) {
        const auto& value=method.at("carrierVelocity");
        if(value=="oppositeFaces")data->carrierVelocity=Electric::Velocity::OppositeFaces;
        else if(value!="cell")throw std::invalid_argument("numerics.electric.carrierVelocity requires cell or oppositeFaces");
    }
    if(!fluid && data->carrierVelocity==Electric::Velocity::OppositeFaces)
        throw std::invalid_argument("oppositeFaces requires projected carrier face velocities. The 3-D conductor uses the prescribed cell velocity");
    const auto& field=planar?planarField(sections,"electricPotential"):volumeField(sections,"electricPotential");
    data->initial=finiteNumber(field.initial,"initial electricPotential");
    bool electrode=false;
    for(int i=0;i<(planar?4:6);++i) {
        const auto& bc=field.boundaries.at(sides[i]);
        const auto where="electricPotential."+sides[i];
        const bool current=bc.at("type")=="fixedCurrentDensity";
        if(bc.contains("contactResistance") && bc.at("type")!="fixedValue" && !current)
            throw std::invalid_argument(where+".contactResistance requires a fixedValue or fixedCurrentDensity electrode");
        if(bc.at("type")=="insulating") {
            Model::Schema{{{"type","string",true}},false}.validate(bc,where);
        } else if(current || bc.at("type")=="fixedValue") {
            Model::Schema{{{"type","string",true},{"value","number",true},{"contactResistance","number"}},false}.validate(bc,where);
            const double value=finiteNumber(bc.at("value"),where);
            if(current)data->normalCurrent[i]=value;
            else {data->potential[i]=value;electrode=true;}
            if(bc.contains("contactResistance")) {
                const double resistance=finiteNumber(bc.at("contactResistance"),where+".contactResistance");
                if(resistance<0.)
                    throw std::invalid_argument(where+".contactResistance must be nonnegative [ohm m^2]");
                if(resistance>0.) {
                    if(!data->contactResistance)data->contactResistance.emplace();
                    (*data->contactResistance)[i]=resistance;
                }
            }
        } else throw std::invalid_argument(where+" requires fixedValue [V], fixedCurrentDensity [A/m^2 outward] or insulating");
    }
    const auto& controls=sections.algorithm;
    if(!electrode) {
        if(!controls.contains("electricReference"))
            throw std::invalid_argument("Without fixed voltage, electricPotential needs algorithm.electricReference with cell and value");
        const auto& ref=controls.at("electricReference");
        Model::Schema{{{"cell","integer",true},{"value","number",true}},false}.validate(ref,"electricReference");
        const double index=finiteNumber(ref.at("cell"),"electricReference.cell");
        if(index<0. || index>std::numeric_limits<int>::max())
            throw std::invalid_argument("Electric reference cell must be a nonnegative active row index");
        data->referenceCell=int(index);
        data->referenceValue=finiteNumber(ref.at("value"),"electricReference.value");
    } else if(controls.contains("electricReference"))
        throw std::invalid_argument("Fixed potential electrodes already set the gauge; remove electricReference");
    if(!sections.electricLinear)throw std::invalid_argument("Missing linearSolvers.electricPotential");
    data->linear=*sections.electricLinear;
    FDM::validateLinearSolverConfig(data->linear,"electricPotential");
    if(data->linear.preconditioner==FDM::LinearPreconditioner::KKTBlockSchur)
        throw std::invalid_argument("The scalar electric potential matrix has no constraint block for KKTBlockSchur");
    return data;
}

void readFields(InputData& data,const NativeCaseSections& sections) {
    const auto& u=volumeField(sections,"U");const auto& p=volumeField(sections,"p");const auto& a=volumeField(sections,"alpha");
    const bool spatial=u.boundaries.at("front").at("type")!="empty";
    for(const auto* f:{&u,&p,&a})for(const char* face:{"front","back"}) {
        const auto& b=f->boundaries.at(face);
        if((b.at("type")=="empty")==spatial || (!spatial && b.size()!=1))
            throw std::invalid_argument("U, p and alpha need two matching empty patches or two physical z boundaries");
    }
    data.boundary.resize(spatial?6:4);
    data.velocity0=cartesian(u.initial,"initial U");
    if(!spatial && data.velocity0[2]!=0.)throw std::invalid_argument("initial U needs a planar [Ux,Uy,0] velocity");
    data.pressure0=finiteNumber(p.initial,"initial p");
    if(a.initial.is_number()) {
        data.alpha0=finiteNumber(a.initial,"initial gas fraction");
        if(data.alpha0!=0 && data.alpha0!=1)
            throw std::invalid_argument("Uniform initial phase needs pure liquid (0) or pure gas (1)");
    } else if(a.initial.contains("cosine")) {
        Model::Schema{{{"cosine","object",true}},false}.validate(a.initial,"initial alpha");
        const auto& wave=a.initial.at("cosine");
        Model::Schema{{{"meanY","number",true},{"amplitude","number",true},
                       {"wavelength","number",true},{"originX","number",true},{"zModulation","object"}},false}
            .validate(wave,"alpha.cosine");
        data.cosine=InputData::Cosine{finiteNumber(wave.at("meanY"),"meanY"),
            finiteNumber(wave.at("amplitude"),"amplitude"),finiteNumber(wave.at("wavelength"),"wavelength"),
            finiteNumber(wave.at("originX"),"originX"),std::nullopt};
        if(!(data.cosine->wavelength>0.))
            throw std::invalid_argument("alpha.cosine requires wavelength > 0 [m]");
        if(wave.contains("zModulation")) {
            if(!spatial)throw std::invalid_argument("alpha.cosine.zModulation requires a three-dimensional volume grid");
            const auto& z=wave.at("zModulation");
            Model::Schema{{{"wavelength","number",true},{"originZ","number",true}},false}
                .validate(z,"alpha.cosine.zModulation");
            const double lambda=finiteNumber(z.at("wavelength"),"zModulation.wavelength");
            if(!(lambda>0.))throw std::invalid_argument("alpha.cosine.zModulation requires wavelength > 0 [m]");
            data.cosine->zModulation=InputData::Cosine::Transverse{lambda,finiteNumber(z.at("originZ"),"originZ")};
        }
    } else if(spatial) {
        const bool gas=a.initial.contains("sphere");
        const bool liquid=a.initial.contains("liquidSphere");
        const bool plural=a.initial.contains("spheres");
        if(int(gas)+int(liquid)+int(plural)!=1 || a.initial.size()!=1)
            throw std::invalid_argument("A three-dimensional alpha field needs sphere, liquidSphere, spheres, cosine or a uniform pure phase");
        const auto add=[&](const P& shape) {
            Model::Schema{{{"centre","array",true},{"radius","number",true}},false}.validate(shape,"initial sphere");
            const double radius=finiteNumber(shape.at("radius"),"sphere radius");
            if(!(radius>0.))throw std::invalid_argument("A sphere radius must be positive [m]");
            data.spheres.push_back({cartesian(shape.at("centre"),"sphere centre"),radius});
        };
        if(plural) {
            const auto& list=a.initial.at("spheres");
            if(!list.is_array() || list.empty())throw std::invalid_argument("alpha.spheres needs a nonempty gas sphere list");
            for(const auto& sphere:list)add(sphere);
        } else {
            data.alpha0=liquid?1.:0.;
            add(a.initial.at(liquid?"liquidSphere":"sphere"));
        }
    } else {
        const bool parcels=a.initial.contains("bubbles");
        const auto readDisk=[&](const P& c) {
            Model::Schema{{{"centre","array",true},{"radius","number",true},
                           {"velocity","array",parcels}},false}.validate(c,"initial disk");
            const auto& centre=c.at("centre");
            const double radius=finiteNumber(c.at("radius"),"disk radius");
            if(centre.size()!=2 || radius<=0.)
                throw std::invalid_argument("Disk needs [x,y] and positive radius");
            InputData::Circle disk{finiteNumber(centre[0],"circle x"),finiteNumber(centre[1],"circle y"),radius,{}};
            if(parcels)disk.velocity=velocity(c.at("velocity"),"bubble velocity");
            else if(c.contains("velocity"))
                throw std::invalid_argument("For individual velocities use alpha.bubbles instead of alpha.circle");
            for(const auto& other:data.disks)
                if(std::hypot(disk.x-other.x,disk.y-other.y)<=radius+other.radius)
                    throw std::invalid_argument("Initial gas disks must be strictly separated");
            data.disks.push_back(disk);
        };
        if(parcels) {
            Model::Schema{{{"bubbles","array",true}},false}.validate(a.initial,"initial alpha");
            if(a.initial.at("bubbles").empty())throw std::invalid_argument("An empty bubble list has no geometry");
            for(const auto& b:a.initial.at("bubbles"))readDisk(b);
        } else if(a.initial.contains("liquidCircle")) {
            Model::Schema{{{"liquidCircle","object",true}},false}.validate(a.initial,"initial alpha");
            data.alpha0=1.;
            readDisk(a.initial.at("liquidCircle"));
        } else {
            Model::Schema{{{"circle","object",true}},false}.validate(a.initial,"initial alpha");
            readDisk(a.initial.at("circle"));
        }
    }
    for(std::size_t i=0;i<data.boundary.size();++i) {
        const auto& id=sides[i];
        data.boundary[i]=patch(u.boundaries.at(id),p.boundaries.at(id),a.boundaries.at(id),id);
        if(!spatial && data.boundary[i].velocity[2]!=0.)
            throw std::invalid_argument(id+" needs a planar [Ux,Uy,0] velocity");
    }
}
} // namespace

void bindImmiscible(CaseConfig& config,const NativeCaseSections& sections) {
    const auto& n=sections.numerics;
    if(!sections.immiscible) {
        if(sections.planarFaces)throw std::invalid_argument("Explicit mesh.planarFaces requires the planar phase volume discretization");
        config.particles=particles(sections,nullptr);
        config.electric=electric(sections,nullptr,nullptr);
        if(config.electric) {
            const auto& solver=config.solver;
            if(config.multiPhaseEnabled || solver.thermophysical || solver.ibm.enabled || solver.turbulence.enabled ||
               solver.boundaries.periodic || config.meshFiles.size()!=1)
                throw std::invalid_argument("Prescribed 3-D current requires one nonperiodic orthogonal source zone without a flow or immersed-boundary equation");
            // 各活动未知量已由对应的约束核验六面和初值。停用子模型可保留输入，派生场仍归模型。
            for(const auto& field:sections.fields) {
                if(field.name=="electricPotential" ||
                   (field.name=="magneticVectorPotential" && sections.electromagnetics->contains("selfField")) ||
                   (field.name=="T" && sections.electromagnetics->contains("heatConduction")))continue;
                throw std::invalid_argument("Unexpected input field "+field.name+
                    " for the 3-D conductor. Supply electricPotential, magneticVectorPotential with selfField, and T with heatConduction");
            }
        }
        config.axialMagnetics=axialMagnetics(sections,false,nullptr);
        if(n.contains("interface") || config.composition.algorithm=="Projection")
            throw std::invalid_argument("Interface reconstruction and face projection require phase properties and the phase volume equation");
        return;
    }
    const auto& solver=config.solver;
    const auto& m=*sections.immiscible;
    Model::Schema{{{"enabled","boolean"},{"phaseSystem","string",true},{"liquid","object",true},
        {"gas","object",true},{"sigma","number",true},{"cellSet","string",true},{"internalWall","string"},
        {"bubbleComponents","object"},{"surfaceForce","string"},{"fluxSections","object"},{"thermal","object"},
        {"resolvedParcels","object"},{"splitNormalSamples","object"},{"fluxCorrectionSamples","object"},{"departureSamples","object"},{"wallSweepSamples","object"},{"wallTractionSamples","object"},{"stressTransferSamples","object"},{"pressureResponseSamples","object"},{"openingFluxSamples","object"},{"interiorShearSamples","object"}},false}.validate(m,"immiscible");
    if(config.multiPhaseEnabled || solver.thermophysical || solver.ibm.enabled || solver.turbulence.enabled ||
       solver.boundaries.periodic || config.time.startTime!=0. || config.meshFiles.size()!=1)
        throw std::invalid_argument("Volume transport requires one fixed source zone, cold start and two immiscible materials; separate EOS, IBM, periodic, turbulence and additional phases are unsupported");
    if(!solver.numerics.timeRecipeDeclared || !(solver.numerics.cfl>0 && solver.numerics.cfl<=.5))
        throw std::invalid_argument("Split phase transport needs an explicit time recipe and 0 < CFL <= 0.5");
    if(n.contains("terms") || n.contains("convection") || n.contains("diffusion") || n.contains("transport") ||
       n.contains("positivity") || n.contains("smoothFlux") || n.contains("boundaryReconstruction"))
        throw std::invalid_argument("Interface face operators do not consume packed or nodal term selections");
    const auto& scheme=n.at("interface");
    Model::Schema{{{"transport","string",true},{"tangentialTransport","string"},{"velocityRecovery","string"},{"sweepSubcycles","integer"},{"momentumTime","string"},{"compression","number"},{"compressionInterpolation","string"},{"fctReconstruction","string"},{"vanLeerEvaluation","string"},{"fctLimiter","string"},{"fctReference","string"},{"fctPrelimit","string"},{"fctBudget","string"},{"fctStencil","string"},{"limiterPasses","integer"},{"geometry","string",true},{"surfaceTension","string",true},
        {"momentum","string",true},{"momentumForm","string"},{"stress","string",true},{"stressTime","string"},{"viscosityTime","string"},{"normalFit","string"},{"normalHistory","number"},{"volumeFitPasses","integer"},{"volumeFitShape","string"},{"intermediateNormal","string"},{"wallNormal","string"},{"fractionWall","any"},{"wallSweep","string"},{"wallMomentum","string"},{"wallTraction","string"},
        {"initialDistance","string"},{"normalUpdate","string"},{"distanceSurface","string"},{"distancePath","string"},{"curvatureFilter","string"},{"distanceNormal","string"},{"curvature","string"},{"heightBend","string"},{"heightBoundary","string"},{"heightSpan","string"},
        {"curvatureProjection","string"},{"capillaryPressure","string"},{"curvatureAveraging","string"},{"curvatureTransfer","string"},
        {"facePredictor","string"},{"historyStart","string"},{"historyDecay","string"},{"openingHistory","string"},{"pressureResponse","string"},{"velocityTransfer","string"},{"stressTransfer","string"},{"normalViscosity","string"},{"interiorShear","string"},{"inletNormal","string"},{"capillaryBalance","string"}},false}.validate(scheme,"numerics.interface");
    const bool coupled=scheme.at("geometry")=="coupledLevelSet";
    const bool algebraic=scheme.at("transport")=="splitVanLeer";
    const bool correction=scheme.at("transport")=="unsplitFCT";
    const bool partitioned=scheme.at("transport")=="unsplitPLIC";
    const bool simultaneous=correction || partitioned;
    if((!algebraic && !simultaneous && scheme.at("transport")!="splitPLIC") || (!coupled && scheme.at("geometry")!="reconstructedDistance") ||
       (scheme.at("surfaceTension")!="balancedCSF" && scheme.at("surfaceTension")!="balancedJump") ||
       (scheme.at("momentum")!="consistentUpwind" && scheme.at("momentum")!="consistentMinmod" && scheme.at("momentum")!="boundedMinmod" && scheme.at("momentum")!="linearUpwind") ||
       (scheme.at("stress")!="symmetricCentral" && scheme.at("stress")!="laplacianTranspose"))
        throw std::invalid_argument("Phase face methods require splitPLIC, splitVanLeer, unsplitPLIC or unsplitFCT, reconstructedDistance or coupledLevelSet, balancedCSF or balancedJump, consistentUpwind, consistentMinmod, boundedMinmod or linearUpwind and symmetricCentral or laplacianTranspose");
    const auto& choice=config.composition;
    if(choice.algorithm!="Projection" || choice.outerCorrectors!=1 || choice.pressureCorrectors<1 ||
       choice.nonOrthogonalCorrectors!=0 || solver.pressure.coupling.momentumRelaxation!=1 ||
       solver.pressure.coupling.pressureRelaxation!=1 || !choice.predictorEquation.empty())
        throw std::invalid_argument("A volume interval needs one outer Projection, a positive corrector count, orthogonal faces and unit relaxation");
    // 投影只声明本次操作真正需要的最小集合。额外变量和方程在模型、用户项全部合并后
    // 由 STATE 所有权、最终 WHAT 数学和编译出的 HOW/WHICH 消费者逐项核对。
    const auto selected=[](const auto& names,const char* id) {
        return std::find(names.begin(),names.end(),id)!=names.end();
    };
    for(const char* id:{"U","p","alpha"})if(!selected(choice.solutionVariables,id))
        throw std::invalid_argument(std::string("Projection needs a solution STATE for ")+id);
    for(const char* id:{"volumeFraction","momentum","continuity"})if(!selected(choice.equations,id))
        throw std::invalid_argument(std::string("Projection needs the WHAT balance ")+id);
    if(coupled!=selected(choice.equations,"levelSetTransport"))
        throw std::invalid_argument(coupled?"coupledLevelSet needs levelSetTransport for the distance predictor":
            "reconstructedDistance has no predictor for the selected levelSetTransport equation");
    auto data=std::make_shared<InputData>();
    if(scheme.at("stress")=="laplacianTranspose")data->stress=InputData::Stress::LaplacianTranspose;
    if(scheme.contains("viscosityTime")) {
        const auto& time=scheme.at("viscosityTime");
        if(time=="transported")data->viscosityTime=InputData::ViscosityTime::Transported;
        else if(time!="stepStart")throw std::invalid_argument("interface.viscosityTime needs stepStart or transported");
    }
    if(scheme.contains("stressTime")) {
        const auto& time=scheme.at("stressTime");
        if(time=="projected")data->stressTime=InputData::StressTime::Projected;
        else if(time!="stepStart")throw std::invalid_argument("interface.stressTime needs stepStart or projected");
    }
    if(choice.pressureCorrectors>1 && !data->projectedStress())
        throw std::invalid_argument("Repeated Projection needs stressTime: projected to refresh the momentum residual between pressure solves");
    if(choice.pressureCorrectors==1 && data->projectedStress())
        throw std::invalid_argument("stressTime: projected needs at least two Projection pressureCorrectors to evaluate stress with a projected velocity");
    if(scheme.at("surfaceTension")=="balancedJump")
        data->surfaceTension=InputData::SurfaceTension::BalancedJump;
    if(scheme.contains("sweepSubcycles")) {
        const double count=finiteNumber(scheme.at("sweepSubcycles"),"interface.sweepSubcycles");
        if(!(count>=1. && count<=std::numeric_limits<int>::max() && std::floor(count)==count))
            throw std::invalid_argument("interface.sweepSubcycles needs a positive integer count");
        if(count>1. && !simultaneous)
            throw std::invalid_argument("interface.sweepSubcycles > 1 needs unsplitFCT or unsplitPLIC: directional momentum uses an intermediate velocity and cannot consume one combined face sweep");
        data->sweepSubcycles=int(count);
    }
    if(scheme.contains("momentumTime")) {
        const auto& time=scheme.at("momentumTime");
        if(time=="subcycle") {
            if(!simultaneous)throw std::invalid_argument("interface.momentumTime=subcycle requires unsplit face masses. Split transport already updates momentum after each axis");
            data->momentumTime=InputData::MomentumTime::Subcycle;
        } else if(time=="projected") {
            if(!simultaneous)
                throw std::invalid_argument("Projected convection requires simultaneous face masses. Split sweeps have two different intermediate states");
            data->momentumTime=InputData::MomentumTime::Projected;
        } else if(time!="stepStart")
            throw std::invalid_argument("interface.momentumTime needs stepStart, subcycle or projected");
    }
    if(scheme.contains("tangentialTransport")) {
        const auto& rule=scheme.at("tangentialTransport");
        if(rule=="circulation" || rule=="pairedCirculation") {
            if(!correction)
                throw std::invalid_argument("Tangential exchange needs unsplitFCT with velocity loops and signed gas and liquid donor budgets");
            if(data->sweepSubcycles>1 && data->momentumTime==InputData::MomentumTime::StepStart)
                throw std::invalid_argument("Tangential counterflow can reverse net mass between sweeps. Use momentumTime: subcycle for signed upwind momentum, or planar projected momentum");
            data->tangentialTransport=rule=="pairedCirculation"?InputData::TangentialTransport::PairedCirculation:
                                                             InputData::TangentialTransport::Circulation;
        } else if(rule!="singleVelocity")
            throw std::invalid_argument("interface.tangentialTransport needs singleVelocity, circulation or pairedCirculation");
    }
    if(scheme.contains("velocityRecovery")) {
        const auto& rule=scheme.at("velocityRecovery");
        if(rule=="interfaceIntegral" || rule=="endpointIntegral") {
            if(!data->tangentialExchange())
                throw std::invalid_argument("interface.velocityRecovery: interfaceIntegral or endpointIntegral needs circulation or pairedCirculation for the mixed-face exchange");
            data->velocityRecovery=rule=="endpointIntegral"?InputData::VelocityRecovery::EndpointIntegral:
                                                           InputData::VelocityRecovery::InterfaceIntegral;
        } else if(rule!="faceMean")
            throw std::invalid_argument("interface.velocityRecovery needs faceMean, interfaceIntegral or endpointIntegral");
    }
    if(simultaneous && scheme.contains("intermediateNormal"))
        throw std::invalid_argument("Unsplit transport updates all faces together and has no intermediate PLIC normal");
    if(scheme.contains("fctLimiter") || scheme.contains("limiterPasses") || scheme.contains("fctStencil")) {
        if(!correction)throw std::invalid_argument("interface.fctLimiter, fctStencil and limiterPasses need the unsplitFCT correction faces");
        if(scheme.contains("fctLimiter")) {
            const auto& rule=scheme.at("fctLimiter");
            if(rule=="localExtrema")data->fctLimiter=InputData::FCTLimiter::LocalExtrema;
            else if(rule=="mulesFCT")data->fctLimiter=InputData::FCTLimiter::MulesFCT;
            else if(rule=="netDonorBudget")data->fctLimiter=InputData::FCTLimiter::NetDonorBudget;
            else if(rule!="donorBudget")throw std::invalid_argument("interface.fctLimiter needs donorBudget, netDonorBudget, localExtrema or mulesFCT");
        }
        if(scheme.contains("fctStencil")) {
            if(!data->twoSidedLimiter())
                throw std::invalid_argument("interface.fctStencil selects the extremum envelope of localExtrema or mulesFCT");
            const auto& stencil=scheme.at("fctStencil");
            if(stencil=="faceNeighbours")data->fctStencil=InputData::FCTStencil::FaceNeighbours;
            else if(stencil!="cellAndFaces")
                throw std::invalid_argument("interface.fctStencil needs cellAndFaces or faceNeighbours");
        }
        if(scheme.contains("limiterPasses")) {
            if(!data->twoSidedLimiter())
                throw std::invalid_argument("interface.limiterPasses controls localExtrema or mulesFCT corrections");
            const double nPass=finiteNumber(scheme.at("limiterPasses"),"interface.limiterPasses");
            if(!(nPass>=1. && nPass<=std::numeric_limits<int>::max() && std::floor(nPass)==nPass))
                throw std::invalid_argument("interface.limiterPasses requires a positive integer");
            data->limiterPasses=int(nPass);
        }
    }
    if(scheme.contains("fctReference")) {
        if(!correction || !data->twoSidedLimiter())
            throw std::invalid_argument("interface.fctReference requires unsplitFCT with localExtrema or mulesFCT");
        const auto& rule=scheme.at("fctReference");
        if(rule=="limitedDonor")data->fctReference=InputData::FCTReference::LimitedDonor;
        else if(rule!="upwind")throw std::invalid_argument("interface.fctReference needs upwind or limitedDonor");
    }
    if(scheme.contains("fctBudget")) {
        if(!correction || !data->twoSidedLimiter())
            throw std::invalid_argument("interface.fctBudget requires an unsplitFCT localExtrema or mulesFCT pair of row budgets");
        const auto& rule=scheme.at("fctBudget");
        if(rule=="faceOutflow")data->fctBudget=InputData::FCTBudget::FaceOutflow;
        else if(rule!="grouped")throw std::invalid_argument("interface.fctBudget requires grouped or faceOutflow");
    }
    if(scheme.contains("fctPrelimit")) {
        const auto& rule=scheme.at("fctPrelimit");
        if(rule=="phaseSupport")data->fctPrelimit=InputData::FCTPrelimit::PhaseSupport;
        else if(rule=="sweptSupport")data->fctPrelimit=InputData::FCTPrelimit::SweptSupport;
        else if(rule!="none")throw std::invalid_argument("interface.fctPrelimit requires none, phaseSupport or sweptSupport");
    }
    if(partitioned)data->transport=InputData::Transport::UnsplitPLIC;
    if(correction) {
        data->transport=InputData::Transport::UnsplitFCT;
        if(scheme.contains("fctReconstruction")) {
            const auto& choice=scheme.at("fctReconstruction");
            if(choice=="vanLeerStrip")data->fctReconstruction=InputData::FCTReconstruction::VanLeerStrip;
            else if(choice=="vanLeerFace")data->fctReconstruction=InputData::FCTReconstruction::VanLeerFace;
            else if(choice=="movingPLIC") {
                data->fctReconstruction=InputData::FCTReconstruction::MovingPLIC;
                data->compression=0.;
            }
            else if(choice!="linearFace")
                throw std::invalid_argument("interface.fctReconstruction requires linearFace, vanLeerStrip, vanLeerFace or movingPLIC for unsplitFCT");
        }
        if(scheme.contains("compression"))
            data->compression=finiteNumber(scheme.at("compression"),"interface.compression");
        if(data->fctReconstruction==InputData::FCTReconstruction::MovingPLIC && data->compression!=0.)
            throw std::invalid_argument("interface.fctReconstruction movingPLIC integrates a translating face cut and requires zero compression");
        if(!(data->compression>=0. && data->compression<=1.))
            throw std::invalid_argument("unsplitFCT needs a face compression in [0,1]");
        if(scheme.contains("compressionInterpolation")) {
            const auto& choice=scheme.at("compressionInterpolation");
            if(choice=="linear")data->compressionInterpolation=InputData::CompressionInterpolation::Linear;
            else if(choice!="advected")
                throw std::invalid_argument("interface.compressionInterpolation needs advected or linear");
            if(data->fctReconstruction==InputData::FCTReconstruction::MovingPLIC)
                throw std::invalid_argument("movingPLIC integrates a translating face cut without an algebraic compression term");
        }
        if(data->counterflow() && !data->twoSidedLimiter())
            throw std::invalid_argument("linear compression with a different advected face value needs localExtrema or mulesFCT to budget outgoing gas and liquid separately on both sides");
        if(data->counterflow() && data->sweepSubcycles>1 && data->momentumTime==InputData::MomentumTime::StepStart)
            throw std::invalid_argument("linear compression can reverse face mass between subcycles. Use subcycle with instantaneous donors or projected with a full-interval implicit net mass donor");
    } else if(scheme.contains("compression") || scheme.contains("compressionInterpolation") || scheme.contains("fctReconstruction"))
        throw std::invalid_argument("interface.compression, interface.compressionInterpolation and interface.fctReconstruction require unsplitFCT");
    if(algebraic) {
        if(scheme.contains("intermediateNormal"))
            throw std::invalid_argument("splitVanLeer uses an axial fraction slope between sweeps and has no intermediate PLIC normal");
        data->transport=InputData::Transport::SplitVanLeer;
    }
    if(scheme.contains("vanLeerEvaluation")) {
        if(!correction || !data->fractionSlope())
            throw std::invalid_argument("interface.vanLeerEvaluation requires an unsplitFCT vanLeerFace or vanLeerStrip donor profile");
        const auto& choice=scheme.at("vanLeerEvaluation");
        if(choice=="endpoint")data->vanLeerEvaluation=InputData::VanLeerEvaluation::Endpoint;
        else if(choice!="slope")throw std::invalid_argument("interface.vanLeerEvaluation requires slope or endpoint");
    }
    if(data->fctPrelimit!=InputData::FCTPrelimit::None && !data->algebraicNormal())
        throw std::invalid_argument(std::string("interface.fctPrelimit ")+(data->sweptSupport()?"sweptSupport":"phaseSupport")+
            " acts on unsplitFCT algebraic candidates before phase budgets. A geometric sweep or split transport has no such candidate");
    if(scheme.contains("momentumForm")) {
        const auto& form=scheme.at("momentumForm");
        if(form=="relativeFlux")data->momentumForm=InputData::MomentumForm::RelativeFlux;
        else if(form=="conservative")data->momentumForm=InputData::MomentumForm::Conservative;
        else throw std::invalid_argument("interface.momentumForm needs conservative or relativeFlux");
    }
    if(scheme.at("momentum")=="linearUpwind") {
        if(!simultaneous)throw std::invalid_argument("linearUpwind requires one velocity gradient at the start of the simultaneous mass update");
        data->momentumFlux=InputData::MomentumFlux::LinearUpwind;
    }
    if(scheme.at("momentum")=="consistentMinmod")data->momentumFlux=InputData::MomentumFlux::SweptMinmod;
    if(scheme.at("momentum")=="boundedMinmod") {
        if(!simultaneous)throw std::invalid_argument("boundedMinmod needs simultaneous outgoing masses and a common donor state in both directions. Split sweeps use different states");
        data->momentumFlux=InputData::MomentumFlux::BoundedMinmod;
    }
    if(scheme.contains("volumeFitPasses")) {
        const double count=finiteNumber(scheme.at("volumeFitPasses"),"interface.volumeFitPasses");
        if(!(count>=0. && count<=std::numeric_limits<int>::max() && std::floor(count)==count))
            throw std::invalid_argument("interface.volumeFitPasses needs a nonnegative integer for the local PLIC fit");
        data->volumeFitPasses=int(count);
    }
    if(scheme.contains("volumeFitShape")) {
        const auto& shape=scheme.at("volumeFitShape");
        if(!data->volumeFitPasses)throw std::invalid_argument("interface.volumeFitShape requires a positive volumeFitPasses");
        if(shape=="osculating")data->volumeFitShape=InputData::VolumeFitShape::Osculating;
        else if(shape!="plane")throw std::invalid_argument("interface.volumeFitShape needs plane or osculating");
    }
    if(scheme.contains("normalFit")) {
        const auto& fit=scheme.at("normalFit");
        if(fit=="pairedCrossing")data->normalFit=InputData::NormalFit::PairedCrossing;
        else if(fit=="opposingHeights")data->normalFit=InputData::NormalFit::OpposingHeights;
        else if(fit=="opposingSlabs")data->normalFit=InputData::NormalFit::OpposingSlabs;
        else if(fit=="separatedSlabs")data->normalFit=InputData::NormalFit::SeparatedSlabs;
        else if(fit=="jointGradient")data->normalFit=InputData::NormalFit::JointGradient;
        else if(fit!="cellStencil")throw std::invalid_argument("interface.normalFit needs cellStencil, pairedCrossing, opposingHeights, opposingSlabs, separatedSlabs or jointGradient");
    }
    if(scheme.contains("normalHistory")) {
        const double weight=finiteNumber(scheme.at("normalHistory"),"interface.normalHistory");
        if(!(weight>=0. && weight<1.))
            throw std::invalid_argument("interface.normalHistory needs a direction weight in [0,1) so the new spatial information remains active");
        data->normalHistory=weight;
    }
    if(scheme.contains("intermediateNormal")) {
        const auto& method=scheme.at("intermediateNormal");
        if(method=="frozenCut")data->intermediateNormal=InputData::IntermediateNormal::FrozenCut;
        else if(method=="mappedCut")data->intermediateNormal=InputData::IntermediateNormal::MappedCut;
        else if(method=="isolatedCut")data->intermediateNormal=InputData::IntermediateNormal::IsolatedCut;
        else if(method!="refit")throw std::invalid_argument("interface.intermediateNormal needs refit, frozenCut, mappedCut or isolatedCut");
    }
    if(scheme.contains("normalViscosity")) {
        const auto& value=scheme.at("normalViscosity");
        if(value=="linear")data->normalViscosity=InputData::NormalViscosity::Linear;
        else if(value!="harmonic")throw std::invalid_argument("interface.normalViscosity needs harmonic or linear");
    }
    if(scheme.contains("interiorShear")) {
        const auto& shear=scheme.at("interiorShear");
        if(shear=="layeredShear")data->interiorShear=InputData::InteriorShear::LayeredShear;
        else if(shear=="linear")data->interiorShear=InputData::InteriorShear::Linear;
        else if(shear!="harmonic")throw std::invalid_argument("interface.interiorShear needs harmonic, linear or layeredShear");
    }
    const auto faceWeight=[&](const std::string& key) {
        const auto& method=scheme.at(key);
        if(method=="faceInertia")return InputData::FaceWeight::FaceInertia;
        if(method=="velocityMean")return InputData::FaceWeight::VelocityMean;
        throw std::invalid_argument("interface."+key+" needs velocityMean or faceInertia");
    };
    if(scheme.contains("velocityTransfer"))data->velocityTransfer=faceWeight("velocityTransfer");
    if(scheme.contains("stressTransfer"))data->stressTransfer=faceWeight("stressTransfer");
    if(scheme.contains("pressureResponse")) {
        const auto& response=scheme.at("pressureResponse");
        if(response=="interpolatedInverse")data->pressureResponse=InputData::PressureResponse::InterpolatedInverse;
        else if(response=="viscousDiagonal" || response=="viscousDualMass") {
            if(!data->projectedStress())
                throw std::invalid_argument("The selected viscous pressure response requires stressTime: projected and repeated pressure correction for the viscous residual");
            data->pressureResponse=response=="viscousDiagonal"?InputData::PressureResponse::ViscousDiagonal:
                InputData::PressureResponse::ViscousDualMass;
        } else if(response!="dualMass")throw std::invalid_argument("interface.pressureResponse needs dualMass, interpolatedInverse, viscousDiagonal or viscousDualMass");
    }
    if(data->projectedConvection()) {
        if(!data->viscousDiagonal())
            throw std::invalid_argument("Projected convection requires viscousDiagonal or viscousDualMass to include the outward mass and viscous diagonal at each pressure correction");
        if(data->usesMassMoment())
            throw std::invalid_argument("Projected convection uses the integrated net face mass and a fixed deferred increment. Swept moments do not specify a donor about that net mass");
    }
    if(scheme.contains("facePredictor")) {
        const auto& predictor=scheme.at("facePredictor");
        if(predictor=="relaxedTransient")data->facePredictor=InputData::FacePredictor::RelaxedTransient;
        else if(predictor=="fluxLimitedTransient")data->facePredictor=InputData::FacePredictor::FluxLimitedTransient;
        else if(predictor=="mismatchCourant")data->facePredictor=InputData::FacePredictor::MismatchCourant;
        else if(predictor!="interpolated")
            throw std::invalid_argument("interface.facePredictor needs interpolated, relaxedTransient, fluxLimitedTransient or mismatchCourant");
    }
    if(scheme.contains("historyStart")) {
        const auto& choice=scheme.at("historyStart");
        if(data->facePredictor==InputData::FacePredictor::Interpolated)
            throw std::invalid_argument("interface.historyStart requires a transient face predictor that reads the old face mismatch");
        if(choice=="cellPredictor")data->historyStart=InputData::HistoryStart::CellPredictor;
        else if(choice=="projectedFaces")data->historyStart=InputData::HistoryStart::ProjectedFaces;
        else throw std::invalid_argument("interface.historyStart needs cellPredictor or projectedFaces");
    }
    if(scheme.contains("historyDecay")) {
        const auto& choice=scheme.at("historyDecay");
        if(data->facePredictor==InputData::FacePredictor::Interpolated)
            throw std::invalid_argument("interface.historyDecay requires a transient face predictor that reads the old face mismatch");
        if(choice=="momentumDiagonal") {
            if(!data->viscousDiagonal())
                throw std::invalid_argument("historyDecay: momentumDiagonal needs the component diagonal assembled for viscousDiagonal or viscousDualMass");
            data->historyDecay=InputData::HistoryDecay::MomentumDiagonal;
        } else if(choice!="rateEstimate")
            throw std::invalid_argument("interface.historyDecay needs rateEstimate or momentumDiagonal");
    }
    if(scheme.contains("openingHistory")) {
        const auto& choice=scheme.at("openingHistory");
        if(choice=="cellPredictor")data->openingHistory=InputData::OpeningHistory::CellPredictor;
        else if(choice!="followFaces")throw std::invalid_argument("interface.openingHistory needs followFaces or cellPredictor");
    }
    if(scheme.contains("distancePath")) {
        const auto& path=scheme.at("distancePath");
        if(path=="euclidean")data->distancePath=InputData::DistancePath::Euclidean;
        else if(path!="fluid")throw std::invalid_argument("interface.distancePath needs fluid or euclidean");
    }
    if(scheme.contains("distanceSurface")) {
        const auto& surface=scheme.at("distanceSurface");
        if(surface=="phaseBoundary")data->distanceSurface=InputData::DistanceSurface::PhaseBoundary;
        else if(surface!="plicCuts")throw std::invalid_argument("interface.distanceSurface needs plicCuts or phaseBoundary");
    }
    if(scheme.contains("curvatureFilter")) {
        const auto& filter=scheme.at("curvatureFilter");
        if(filter=="symmetric")data->curvatureFilter=InputData::CurvatureFilter::Symmetric;
        else if(filter!="normalized")throw std::invalid_argument("interface.curvatureFilter needs normalized or symmetric");
    }
    if(scheme.contains("distanceNormal")) {
        const auto& normal=scheme.at("distanceNormal");
        if(normal=="meanResultant")data->distanceNormal=InputData::DistanceNormal::MeanResultant;
        else if(normal!="unit")throw std::invalid_argument("interface.distanceNormal needs unit or meanResultant");
    }
    if(scheme.contains("curvature")) {
        const auto& curvature=scheme.at("curvature");
        if(curvature=="fractionDivergence") {
            if(scheme.contains("curvatureFilter") || scheme.contains("distanceNormal"))
                throw std::invalid_argument("fractionDivergence uses the interpolated Gauss gradient of gas fraction, without a distance filter or distance normal");
            data->curvature=InputData::Curvature::FractionDivergence;
        } else if(curvature=="heightDistance")data->curvature=InputData::Curvature::HeightDistance;
        else if(curvature=="turnWeightedHeight")data->curvature=InputData::Curvature::TurnWeightedHeight;
        else if(curvature!="distanceDivergence")
            throw std::invalid_argument("interface.curvature needs distanceDivergence, fractionDivergence, heightDistance or turnWeightedHeight");
    }
    if(scheme.contains("heightBoundary")) {
        if(!data->usesHeight())throw std::invalid_argument("interface.heightBoundary needs height columns");
        const auto& closure=scheme.at("heightBoundary");
        if(closure=="wettingTrace")data->heightBoundary=InputData::HeightBoundary::WettingTrace;
        else if(closure=="orthogonalWall")data->heightBoundary=InputData::HeightBoundary::OrthogonalWall;
        else if(closure!="fullStencil")
            throw std::invalid_argument("interface.heightBoundary needs fullStencil, wettingTrace or orthogonalWall");
    }
    if(scheme.contains("heightSpan")) {
        if(!data->usesHeight())throw std::invalid_argument("interface.heightSpan needs height columns");
        const auto& span=scheme.at("heightSpan");
        if(span=="boundedBranch")data->heightSpan=InputData::HeightSpan::BoundedBranch;
        else if(span=="shiftedBranch")data->heightSpan=InputData::HeightSpan::ShiftedBranch;
        else if(span!="fullColumn")throw std::invalid_argument("interface.heightSpan needs fullColumn, boundedBranch or shiftedBranch");
    }
    if(scheme.contains("heightBend")) {
        if(!data->usesHeight())
            throw std::invalid_argument("interface.heightBend needs height columns from heightDistance or turnWeightedHeight");
        const auto& bend=scheme.at("heightBend");
        if(bend=="arcCorrected")data->heightBend=InputData::HeightBend::ArcCorrected;
        else if(bend=="integratedArc")data->heightBend=InputData::HeightBend::IntegratedArc;
        else if(bend=="sphereCorrected")data->heightBend=InputData::HeightBend::SphereCorrected;
        else if(bend=="integratedSphere")data->heightBend=InputData::HeightBend::IntegratedSphere;
        else if(bend=="diagonalSphere")data->heightBend=InputData::HeightBend::DiagonalSphere;
        else if(bend=="waveCorrected")data->heightBend=InputData::HeightBend::WaveCorrected;
        else if(bend!="central")throw std::invalid_argument("interface.heightBend needs central, arcCorrected, integratedArc, sphereCorrected, integratedSphere, diagonalSphere or waveCorrected");
    }
    if(scheme.contains("curvatureProjection")) {
        const auto& projection=scheme.at("curvatureProjection");
        if(projection=="tangentPatch")data->curvatureProjection=InputData::CurvatureProjection::TangentPatch;
        else if(projection=="normalizedPatch")data->curvatureProjection=InputData::CurvatureProjection::NormalizedPatch;
        else if(projection=="joinedCuts")data->curvatureProjection=InputData::CurvatureProjection::JoinedCuts;
        else if(projection=="sharedTrace")data->curvatureProjection=InputData::CurvatureProjection::SharedTrace;
        else if(projection=="matchedTrace")data->curvatureProjection=InputData::CurvatureProjection::MatchedTrace;
        else if(projection=="circularPockets")data->curvatureProjection=InputData::CurvatureProjection::CircularPockets;
        else if(projection=="circleResidual")data->curvatureProjection=InputData::CurvatureProjection::CircleResidual;
        else if(projection!="cellwise")throw std::invalid_argument("interface.curvatureProjection needs cellwise, joinedCuts, sharedTrace, matchedTrace, circularPockets, circleResidual, tangentPatch or normalizedPatch");
    }
    if(scheme.contains("capillaryPressure")) {
        const auto& choice=scheme.at("capillaryPressure");
        if(choice=="firstCircle")data->capillaryPressure=InputData::CapillaryPressure::FirstCircle;
        else if(choice!="full")throw std::invalid_argument("interface.capillaryPressure requires full or firstCircle");
    }
    if(scheme.contains("curvatureAveraging")) {
        const auto& average=scheme.at("curvatureAveraging");
        if(average=="patchAverage")data->curvatureAveraging=InputData::CurvatureAveraging::PatchAverage;
        else if(average=="patchCorrected")data->curvatureAveraging=InputData::CurvatureAveraging::PatchCorrected;
        else if(average!="none")throw std::invalid_argument("interface.curvatureAveraging needs none, patchAverage or patchCorrected");
    }
    if(scheme.contains("curvatureTransfer")) {
        const auto& transfer=scheme.at("curvatureTransfer");
        if(transfer=="cutLength")data->curvatureTransfer=InputData::CurvatureTransfer::CutLength;
        else if(transfer=="cutArea")data->curvatureTransfer=InputData::CurvatureTransfer::CutArea;
        else if(transfer=="variationWeighted")data->curvatureTransfer=InputData::CurvatureTransfer::VariationWeighted;
        else if(transfer=="faceTrace" || transfer=="traceVariation") {
            if(data->surfaceTension!=InputData::SurfaceTension::BalancedCSF)
                throw std::invalid_argument("interface.curvatureTransfer faceTrace and traceVariation need balancedCSF. A centre step does not supply the two continuous half-face indicator changes");
            data->curvatureTransfer=transfer=="faceTrace" ? InputData::CurvatureTransfer::FaceTrace
                                                           : InputData::CurvatureTransfer::TraceVariation;
        } else if(transfer!="arithmetic")throw std::invalid_argument("interface.curvatureTransfer needs arithmetic, cutLength, cutArea, faceTrace, traceVariation or variationWeighted");
    }
    if(scheme.contains("capillaryBalance")) {
        const auto& balance=scheme.at("capillaryBalance");
        if(balance=="closedSupport")data->capillaryBalance=InputData::CapillaryBalance::ClosedSupport;
        else if(balance=="circulation")data->capillaryBalance=InputData::CapillaryBalance::Circulation;
        else if(balance=="subcellCirculation")data->capillaryBalance=InputData::CapillaryBalance::SubcellCirculation;
        else if(balance!="local")throw std::invalid_argument("interface.capillaryBalance needs local, closedSupport, circulation or subcellCirculation");
    }
    if(scheme.contains("wallSweep")) {
        const auto& choice=scheme.at("wallSweep");
        if(choice=="linearNoSlip")data->wallSweep=InputData::WallSweep::LinearNoSlip;
        else if(choice!="uniform")throw std::invalid_argument("interface.wallSweep needs uniform or linearNoSlip");
    }
    if(scheme.contains("wallMomentum")) {
        const auto& choice=scheme.at("wallMomentum");
        if(choice=="linearNoSlip")data->wallMomentum=InputData::WallMomentum::LinearNoSlip;
        else if(choice!="uniform")throw std::invalid_argument("interface.wallMomentum needs uniform or linearNoSlip");
    }
    if(scheme.contains("wallTraction")) {
        const auto& choice=scheme.at("wallTraction");
        if(choice=="layeredShear")data->wallTraction=InputData::WallTraction::LayeredShear;
        else if(choice=="contactMixture")data->wallTraction=InputData::WallTraction::ContactMixture;
        else if(choice!="cellMixture")throw std::invalid_argument("interface.wallTraction needs cellMixture, contactMixture or layeredShear");
    }
    if(data->deferredTranspose() && data->interiorShear==InputData::InteriorShear::LayeredShear)
        throw std::invalid_argument("laplacianTranspose interpolates the two cell stresses. Layered interior shear instead needs a single joint mass-centroid gradient");
    if(data->transportedViscosity() && (data->wallTraction==InputData::WallTraction::LayeredShear ||
                                       data->interiorShear==InputData::InteriorShear::LayeredShear))
        throw std::invalid_argument("viscosityTime: transported needs a viscosity bound before sweeping. Layered shear resistance and mass-centroid lengths are only bounded for the known step-start cut");
    const auto observer=[&](const std::string& name,std::optional<int>& interval) {
        if(!m.contains(name))return;
        const auto& samples=m.at(name);
        const bool correctionFaces=name=="fluxCorrectionSamples";
        if(correctionFaces)
            Model::Schema{{{"enabled","boolean"},{"intervalSteps","integer"},{"selection","string"}},false}.validate(samples,name);
        else Model::Schema{{{"enabled","boolean"},{"intervalSteps","integer"}},false}.validate(samples,name);
        if(!samples.value("enabled",true))return;
        if(correctionFaces && samples.contains("selection")) {
            const auto& choice=samples.at("selection");
            if(choice=="activeCells")data->sampleAllCorrections=true;
            else if(choice!="affected")throw std::invalid_argument("fluxCorrectionSamples.selection requires affected or activeCells");
        }
        if(!samples.contains("intervalSteps"))throw std::invalid_argument(name+" needs intervalSteps");
        const double step=finiteNumber(samples.at("intervalSteps"),name+".intervalSteps");
        if(!(step>=1. && step<=std::numeric_limits<int>::max() && std::floor(step)==step))
            throw std::invalid_argument(name+".intervalSteps needs a positive integer count");
        interval=int(step);
    };
    observer("splitNormalSamples",data->splitSampleInterval);
    observer("fluxCorrectionSamples",data->correctionSampleInterval);
    observer("departureSamples",data->departureSampleInterval);
    observer("wallSweepSamples",data->wallSampleInterval);
    observer("wallTractionSamples",data->tractionSampleInterval);
    observer("stressTransferSamples",data->stressSampleInterval);
    observer("pressureResponseSamples",data->responseSampleInterval);
    observer("openingFluxSamples",data->openingSampleInterval);
    observer("interiorShearSamples",data->interiorShearSampleInterval);
    if(scheme.contains("inletNormal")) {
        const auto& inlet=scheme.at("inletNormal");
        if(inlet=="pureTrace")data->inletNormal=InputData::InletNormal::PureTrace;
        else if(inlet!="interior")throw std::invalid_argument("interface.inletNormal needs interior or pureTrace");
    }
    using Trace=InputData::FractionWall;
    const bool traction=data->wallTraction==InputData::WallTraction::ContactMixture;
    if(traction)data->tractionWall=Trace::ContactTrace;
    if(scheme.contains("fractionWall")) {
        const auto& trace=scheme.at("fractionWall");
        const bool normal=data->algebraicNormal(),slope=normal && data->fractionSlope();
        const bool bend=data->curvature==InputData::Curvature::FractionDivergence;
        if(trace.is_object()) {
            Model::Schema{{{"compression","string"},{"slope","string"},{"curvature","string"},{"traction","string"}},false}
                .validate(trace,"interface.fractionWall");
            if(trace.empty())throw std::invalid_argument("interface.fractionWall needs a wall trace consumer");
            const auto select=[&](const char* key,bool active,const char* need,bool gradient,Trace& dest,bool cell=true) {
                if(!trace.contains(key))return;
                const auto& rule=trace.at(key);
                const std::string path=std::string("interface.fractionWall.")+key;
                if(!active)throw std::invalid_argument(path+" needs "+need);
                if(rule=="carriedGradient")dest=Trace::CarriedGradient;
                else if(rule=="contactGradient" && gradient)dest=Trace::ContactGradient;
                else if(rule=="contactTrace" && !gradient)dest=Trace::ContactTrace;
                else if(rule=="cell" && cell)dest=Trace::Cell;
                else throw std::invalid_argument(path+" needs "+(gradient?"cell, contactGradient or carriedGradient":
                    !cell?"contactTrace or carriedGradient (use wallTraction: cellMixture for cell viscosity)":
                                               "cell, contactTrace or carriedGradient"));
            };
            select("compression",normal,"the algebraic unsplitFCT normal",true,data->compressionWall);
            select("slope",slope,"vanLeerFace or vanLeerStrip in unsplitFCT",false,data->slopeWall);
            select("curvature",bend,"fractionDivergence",true,data->curvatureWall);
            select("traction",traction,"wallTraction: contactMixture",false,data->tractionWall,false);
        } else {
            // 一个标量是常用配方。执行层只看上面的四个离散选择，不保留第二个总开关。
            const bool history=trace=="carriedGradient";
            if(trace=="contactTrace" && !slope)
                throw std::invalid_argument("fractionWall: contactTrace needs unsplitFCT with vanLeerFace or vanLeerStrip to sample the wall trace in the donor slope");
            if(history && !normal && !bend && !traction)
                throw std::invalid_argument("fractionWall: carriedGradient needs a fraction gradient for compression or curvature, or contactMixture wall traction");
            if(trace=="contactGradient" && !normal && !bend)
                throw std::invalid_argument("interface.fractionWall=contactGradient needs a Gauss fraction gradient in fractionDivergence or algebraic unsplitFCT");
            if(history || trace=="contactGradient" || trace=="contactTrace") {
                const auto method=history?Trace::CarriedGradient:Trace::ContactGradient;
                if(normal)data->compressionWall=method;
                if(bend)data->curvatureWall=method;
                if(slope && (history || trace=="contactTrace"))data->slopeWall=history?Trace::CarriedGradient:Trace::ContactTrace;
                if(history && traction)data->tractionWall=Trace::CarriedGradient;
            } else if(trace!="cell")throw std::invalid_argument("interface.fractionWall needs cell, contactGradient, contactTrace, carriedGradient or a mapping of compression, slope, curvature and traction");
        }
    }
    if(scheme.contains("wallNormal")) {
        const auto& wall=scheme.at("wallNormal");
        if(wall=="constrainedPLIC")data->wallNormal=InputData::WallNormal::ConstrainedPLIC;
        else if(wall!="face")throw std::invalid_argument("interface.wallNormal needs face or constrainedPLIC");
    }
    if(m.contains("surfaceForce")) {
        const auto& force=m.at("surfaceForce");
        if(force=="densityWeightedCSF")data->surfaceForce=InputData::SurfaceForce::DensityWeightedCSF;
        else if(force!="CSF")throw std::invalid_argument("immiscible.surfaceForce needs CSF or densityWeightedCSF");
    }
    if(m.contains("resolvedParcels")) {
        const auto& p=m.at("resolvedParcels");
        Model::Schema{{{"enabled","boolean"},{"captureCells","integer"},{"releaseCells","integer"},{"connectivity","string"},
                       {"startTime","number"},{"endTime","number"}},false}.validate(p,"resolvedParcels");
        if(p.value("enabled",true)) {
            const auto cells=[&](const std::string& key) {
                if(!p.contains(key))throw std::invalid_argument("resolvedParcels requires "+key);
                const double value=finiteNumber(p.at(key),"resolvedParcels."+key);
                if(value<1 || value>std::numeric_limits<int>::max() || std::floor(value)!=value)
                    throw std::invalid_argument("resolvedParcels."+key+" must be a positive integer cell count");
                return int(value);
            };
            auto& policy=data->resolvedParcels.emplace();
            if(p.contains("connectivity")) {
                const auto& connection=p.at("connectivity");
                if(connection=="positiveCells")policy.connectivity=InputData::GasConnectivity::PositiveCells;
                else if(connection!="plicAperture")
                    throw std::invalid_argument("resolvedParcels.connectivity requires plicAperture or positiveCells");
            }
            policy.captureCells=cells("captureCells");
            policy.releaseCells=p.contains("releaseCells")?cells("releaseCells"):policy.captureCells;
            if(policy.releaseCells<policy.captureCells)
                throw std::invalid_argument("resolvedParcels.releaseCells must be at least captureCells");
            if(p.contains("startTime"))policy.startTime=finiteNumber(p.at("startTime"),"resolvedParcels.startTime");
            if(p.contains("endTime"))policy.endTime=finiteNumber(p.at("endTime"),"resolvedParcels.endTime");
            if(policy.startTime<0. || (policy.endTime && *policy.endTime<=policy.startTime))
                throw std::invalid_argument("resolvedParcels requires 0 <= startTime < endTime");
        }
    }
    if(m.contains("bubbleComponents")) {
        const auto& output=m.at("bubbleComponents");
        Model::Schema{{{"enabled","boolean"},{"intervalSteps","integer"},{"budget","string"},
                       {"startTime","number"},{"endTime","number"}},false}.validate(output,"bubbleComponents");
        if(output.value("enabled",true)) {
            const double interval=finiteNumber(output.at("intervalSteps"),"bubbleComponents.intervalSteps");
            if(interval<1. || interval>std::numeric_limits<int>::max())
                throw std::invalid_argument("bubbleComponents.intervalSteps needs a positive step count");
            auto& sample=data->components.emplace();
            sample.intervalSteps=int(interval);
            if(output.contains("budget")) {
                if(output.at("budget")!="sweptGas")
                    throw std::invalid_argument("bubbleComponents.budget requires sweptGas");
                sample.sweptGas=true;
            }
            if(output.contains("startTime"))sample.startTime=finiteNumber(output.at("startTime"),"bubbleComponents.startTime");
            if(output.contains("endTime"))sample.endTime=finiteNumber(output.at("endTime"),"bubbleComponents.endTime");
            if(sample.startTime && sample.endTime && *sample.startTime>*sample.endTime)
                throw std::invalid_argument("bubbleComponents.startTime exceeds its endTime");
        }
    }
    if(!partitioned && data->departureSampleInterval)
        throw std::invalid_argument("departureSamples requires unsplitPLIC and its two disjoint geometric partitions");
    if(!correction && data->correctionSampleInterval)
        throw std::invalid_argument("fluxCorrectionSamples requires the shared face inventory of unsplitFCT");
    if(simultaneous && (data->splitSampleInterval || data->wallSampleInterval ||
       data->wallSweep!=InputData::WallSweep::Uniform || data->wallMomentum!=InputData::WallMomentum::Uniform))
        throw std::invalid_argument("Unsplit transport has no intermediate cuts or directional wall profiles for splitNormalSamples, wallSweepSamples, linearNoSlip sweep or wall momentum");
    if(data->linearTransport() && data->splitSampleInterval)
        throw std::invalid_argument("splitNormalSamples requires intermediate PLIC normals; splitVanLeer only reconstructs endpoint cuts");
    data->liquid=material(m.at("liquid"),"liquid");
    data->gas=material(m.at("gas"),"gas");
    data->sigma=finiteNumber(m.at("sigma"),"surface tension");
    if(data->sigma<0)throw std::invalid_argument("Surface tension must be nonnegative");
    data->cellSet=m.at("cellSet").get<std::string>();
    if(data->cellSet.empty())throw std::invalid_argument("Empty active cellSet");
    readFields(*data,sections);
    if(m.contains("fluxSections")) {
        const auto& output=m.at("fluxSections");
        Model::Schema{{{"enabled","boolean"},{"sections","array"}},false}.validate(output,"fluxSections");
        if(output.value("enabled",true)) {
            if(!output.contains("sections") || output.at("sections").empty())
                throw std::invalid_argument("fluxSections requires a non-empty sections list");
            std::set<std::string> names;
            for(const auto& section:output.at("sections")) {
                Model::Schema{{{"name","string",true},{"axis","string",true},{"position","number",true},
                               {"span","array",true}},false}.validate(section,"fluxSections.sections");
                const auto name=section.at("name").get<std::string>();
                const auto& axis=section.at("axis");
                const auto& span=section.at("span");
                if(name.empty() || name.find_first_not_of("ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789_-")!=std::string::npos ||
                   !names.insert(name).second)
                    throw std::invalid_argument("Flux section names must be unique nonempty identifiers using letters, digits, - or _");
                const bool spatial=data->spatial();
                if(axis!="x" && axis!="y" && !(spatial && axis=="z"))
                    throw std::invalid_argument("Flux section "+name+" needs a physical axis "+(spatial?"x, y or z":"x or y"));
                if(span.size()!=2 || (spatial && (!span[0].is_array() || !span[1].is_array())))
                    throw std::invalid_argument("Flux section "+name+(spatial?
                        " needs two transverse spans [[lower, upper], [lower, upper]] in x/y/z order excluding its axis":
                        " needs one transverse span [lower, upper]"));
                InputData::FluxSection cut{name,axis=="x"?0:axis=="y"?1:2,finiteNumber(section.at("position"),name+".position"),{}};
                for(int d=0;d<(spatial?2:1);++d) {
                    const auto& bounds=spatial?span[d]:span;
                    if(bounds.size()!=2 || !bounds[0].is_number() || !bounds[1].is_number())
                        throw std::invalid_argument("Flux section "+name+" needs two numeric face positions per transverse span");
                    const double lo=finiteNumber(bounds[0],name+".span"),hi=finiteNumber(bounds[1],name+".span");
                    if(!(hi>lo))throw std::invalid_argument("Flux section "+name+" needs increasing spans in metres");
                    cut.span[d]={lo,hi};
                }
                data->fluxSections.push_back(std::move(cut));
            }
        }
    }
    if(scheme.contains("initialDistance")) {
        const auto& rule=scheme.at("initialDistance");
        if(rule=="exactCircle")data->initialDistance=InputData::InitialDistance::ExactCircle;
        else if(rule!="cutSurface")throw std::invalid_argument("interface.initialDistance needs cutSurface or exactCircle");
        if(data->spatial())throw std::invalid_argument("interface.initialDistance selects planar cut or circle geometry; the 3D initial surface is defined by the sphere or box cut");
    } else if(!data->disks.empty() && data->disks.front().velocity)
        data->initialDistance=InputData::InitialDistance::ExactCircle;
    if(data->exactCircleDistance() && data->disks.empty())
        throw std::invalid_argument("interface.initialDistance exactCircle needs alpha.circle, alpha.liquidCircle or alpha.bubbles");
    if(scheme.contains("normalUpdate")) {
        const auto& rule=scheme.at("normalUpdate");
        if(rule=="relativeFit")data->normalUpdate=InputData::NormalUpdate::RelativeFit;
        else if(rule!="refit")throw std::invalid_argument("interface.normalUpdate needs refit or relativeFit");
        if(data->relativeFit() && (!coupled || data->spatial()))
            throw std::invalid_argument("interface.normalUpdate relativeFit needs planar coupledLevelSet with its step-start published cut normal and distance predictor");
    }
    if(data->circleResidual() || data->separatesPressure()) {
        if(data->spatial() || data->disks.empty())
            throw std::invalid_argument("circleResidual and firstCircle require planar alpha.circle, alpha.liquidCircle or alpha.bubbles");
        for(const auto& disk:data->disks)
            if(!(disk.radius>0. && std::isfinite(1./disk.radius) && std::isfinite(data->sigma/disk.radius)))
                throw std::invalid_argument("Initial circle needs a finite inverse radius and finite Young-Laplace pressure");
        if(data->circleResidual() && (!data->usesHeight() || data->heightBend!=InputData::HeightBend::IntegratedArc))
            throw std::invalid_argument("interface.curvatureProjection circleResidual needs integratedArc height curvature and complete initial mixed-cell height support");
        if(data->separatesPressure() && data->capillaryBalance==InputData::CapillaryBalance::ClosedSupport)
            throw std::invalid_argument("firstCircle needs pressure-equivalent face differences. closedSupport acts on the full moment of each contact group");
    }
    if(!data->spatial() && data->distancePath!=InputData::DistancePath::Fluid)
        throw std::invalid_argument("2D masked distance follows the fluid around a reentrant corner. distancePath: euclidean requires the 3D cut search");
    if(!data->spatial() && data->normalHistory>0.)
        throw std::invalid_argument("interface.normalHistory requires 3D retained fractions and the incoming minority volume direction");
    if(!data->spatial() && data->integrateInterface())
        throw std::invalid_argument("interfaceIntegral and endpointIntegral require a three-dimensional projection with cubic cell impulse recovery");
    config.particles=particles(sections,data.get());
    if(config.particles && config.particles->sphere && (data->liquid.variable() || data->gas.variable()))
        throw std::invalid_argument("Inertial spheres need a Newtonian carrier. No shear-dependent particle drag or relaxation time is defined");
    config.axialMagnetics=axialMagnetics(sections,true,config.particles.get());
    config.electric=electric(sections,data.get(),config.particles.get());
    // 这里只核对端子与组成。法速来自最终 WHAT，定流也须等全部模型和用户贡献合并后才可求值。
    for(std::size_t i=0;i<data->boundary.size();++i) {
        auto& b=data->boundary[i];
        if(!b.faradaic)continue;
        const auto where="U."+sides[i]+".faradaicInlet";
        if(b.solvedFeed()) {
            if(!config.electric || !config.electric->potential[i] || b.gasFraction!=1.)
                throw std::invalid_argument(where+" current: solved needs a fixedValue electricPotential on the same side and pure gas (alpha=1)");
            if(config.electric->electrodeIteration && data->integrateInterface())
                throw std::invalid_argument(where+" electrodeIteration needs velocityRecovery: faceMean. Integral recovery reuses the frozen pressure predictor and face response before the next iteration");
            continue;
        }
        if(!config.electric || !config.electric->normalCurrent[i] || b.gasFraction!=1.)
            throw std::invalid_argument(where+" requires active electromagnetics, fixedCurrentDensity on the same side and pure gas (alpha=1)");
    }
    if(data->spatial()) {
        // 六个物理面须由真实空间模板、一个体积计划共同支持。不同模型在组合点报告各自缺少的量。
        if(config.axialMagnetics || data->resolvedParcels)
            throw std::invalid_argument("3D volume projection lacks parcel allocation and axial magnetic potential bindings");
        if(sections.planarFaces)
            throw std::invalid_argument("3D volume.sweep requires uniformly spaced cubic cells. planarFaces gives only two metrics");
        if(data->components || data->departureSampleInterval ||
           data->tractionSampleInterval || data->interiorShearSampleInterval || data->responseSampleInterval ||
           data->wallSampleInterval || data->stressSampleInterval || data->splitSampleInterval)
            throw std::invalid_argument("The requested two-dimensional face or component observer cannot measure 3D surfaces. plicNormal and plicArea are registered by the spatial interface");
        if(data->transport!=InputData::Transport::UnsplitFCT)
            throw std::invalid_argument("3D volume.sweep needs unsplitFCT to define one six-face phase demand");
        if(data->usesMassMoment() || data->deferredTranspose())
            throw std::invalid_argument("3D momentum.predict needs consistentUpwind or linearUpwind and symmetricCentral stress. No spatial swept moments or deferred transpose are bound");
        if(data->interiorShear==InputData::InteriorShear::LayeredShear || data->wallTraction==InputData::WallTraction::LayeredShear ||
           data->wallMomentum!=InputData::WallMomentum::Uniform || data->wallSweep!=InputData::WallSweep::Uniform)
            throw std::invalid_argument("3D viscous traction needs linear or harmonic interior shear and cellMixture or contactMixture at the wall. Integrated two-dimensional wall profiles do not define a surface");
        if(data->normalFit==InputData::NormalFit::PairedCrossing || data->distanceSurface!=InputData::DistanceSurface::PlicCuts ||
           data->distanceNormal!=InputData::DistanceNormal::Unit ||
           data->curvatureFilter!=InputData::CurvatureFilter::Normalized ||
           (data->heightBend!=InputData::HeightBend::Central && data->heightBend!=InputData::HeightBend::SphereCorrected &&
            data->heightBend!=InputData::HeightBend::WaveCorrected && data->heightBend!=InputData::HeightBend::IntegratedSphere &&
            data->heightBend!=InputData::HeightBend::DiagonalSphere) ||
           data->curvature==InputData::Curvature::TurnWeightedHeight ||
           (data->curvatureProjection!=InputData::CurvatureProjection::Cellwise && !data->tangentPatch()) ||
           (data->curvatureTransfer!=InputData::CurvatureTransfer::Arithmetic && data->curvatureTransfer!=InputData::CurvatureTransfer::CutArea))
            throw std::invalid_argument("3D interface geometry requires cellStencil, opposingHeights, opposingSlabs, separatedSlabs or jointGradient, finite plicCuts, normalized distance, wallNormal face or constrainedPLIC, cellwise, tangentPatch or normalizedPatch curvature and arithmetic or cutArea face transfer. heightDistance uses fullStencil, orthogonalWall or wettingTrace 3x3x7 columns (fullColumn, boundedBranch or shiftedBranch) with central, sphereCorrected, integratedSphere or diagonalSphere bend, or a full 13-column waveCorrected graph");
        if(data->sigma>0. && data->capillaryBalance==InputData::CapillaryBalance::ClosedSupport &&
           data->pairedExchange() && data->surfaceTension==InputData::SurfaceTension::BalancedJump)
            throw std::invalid_argument("3D closedSupport with pairedCirculation needs balancedCSF. A mixed pair can carry a torque outside every positive balancedJump support");
        const bool wetting=data->heightBoundary==InputData::HeightBoundary::WettingTrace;
        if(wetting && data->heightBend!=InputData::HeightBend::IntegratedSphere &&
           data->heightBend!=InputData::HeightBend::DiagonalSphere)
            throw std::invalid_argument("3D wettingTrace needs integratedSphere or diagonalSphere for the one-sided surface normal and normal curvature at contact");
        if(data->tangentPatch() && !data->usesHeight())
            throw std::invalid_argument("tangentPatch and normalizedPatch need heightDistance, its direct curvature numerator and support");
        for(const auto& b:data->boundary) {
            if(b.liquidAngle!=90. && !wetting && (data->heightSpan==InputData::HeightSpan::ShiftedBranch || data->tangentPatch()))
                throw std::invalid_argument("3D shifted or projected heights need heightBoundary wettingTrace to retain a non-orthogonal wall normal flux");
            if(b.gasFraction!=0. && b.gasFraction!=1.)
                throw std::invalid_argument("3D interface distance at inflow or backflow requires pure gas or pure liquid");
        }
    } else if(data->tangentPatch())
        throw std::invalid_argument("tangentPatch and normalizedPatch need physical 3D PLIC areas and two transverse directions");
    else if(data->normalFit==InputData::NormalFit::JointGradient)
        throw std::invalid_argument("jointGradient requires synchronized three-layer 3D volume rays and the cubic cell metric");
    else if(data->opposing())
        throw std::invalid_argument("opposingHeights, opposingSlabs or separatedSlabs needs two transverse directions and three synchronized layers of 3D fractions");
    else if(data->heightSpan==InputData::HeightSpan::ShiftedBranch)
        throw std::invalid_argument("shiftedBranch requires 3D surfaces. Planar offset integral arcs use boundedBranch and integratedArc");
    else if(data->heightBend==InputData::HeightBend::WaveCorrected)
        throw std::invalid_argument("waveCorrected needs two transverse directions for the 13-column cubic graph");
    else if(data->heightBend==InputData::HeightBend::DiagonalSphere)
        throw std::invalid_argument("diagonalSphere requires seven area-averaged height columns in three dimensions");
    else if(data->heightBend==InputData::HeightBend::IntegratedSphere)
        throw std::invalid_argument("integratedSphere requires nine area-averaged height columns in three dimensions");
    else if(data->heightBend==InputData::HeightBend::SphereCorrected)
        throw std::invalid_argument("sphereCorrected requires a 3D surface with two transverse height slopes");
    else if(data->curvatureTransfer==InputData::CurvatureTransfer::CutArea)
        throw std::invalid_argument("cutArea needs three physical directions. A planar PLIC has a length, not an area");
    if(m.contains("thermal"))readThermal(*data,sections,config,m.at("thermal"));
    for(std::size_t i=0;i<data->boundary.size();++i) {
        const auto& b=data->boundary[i];
        // 定势产气在电势求解后逐面检查电流方向。这里没有可代入的均匀法速。
        if(b.kind==Patch::Kind::Velocity && !b.faradaic && (i%2?1.:-1.)*b.velocity[i/2]>=0.)
            throw std::invalid_argument("Prescribed gas fraction requires strictly inward velocity on "+sides[i]);
        if(data->inletNormal==InputData::InletNormal::PureTrace && b.kind==Patch::Kind::Velocity &&
           b.gasFraction!=0. && b.gasFraction!=1.)
            throw std::invalid_argument("pureTrace requires a pure incoming phase at "+sides[i]);
        if(coupled && b.gasFraction!=0. && b.gasFraction!=1.)
            throw std::invalid_argument("Level-set inflow or backflow needs a pure phase to define its distance sign");
    }
    if(m.contains("internalWall")) {
        const auto end=sides.begin()+data->boundary.size();
        auto pos=std::find(sides.begin(),end,m.at("internalWall").get<std::string>());
        if(pos==end || data->boundary[pos-sides.begin()].kind!=Patch::Kind::NoSlip)
            throw std::invalid_argument("internalWall must reference a stationary noSlip side");
        data->internalWall=int(pos-sides.begin());
    }
    const auto& src=solver.sources;
    if(src.enabled.size()!=src.gravity.size() || src.gravity.size()>1 ||
        (!src.gravity.empty() && (src.gravity[0].zone!="all" || (!data->spatial() && src.gravity[0].value.z!=0))))
        throw std::invalid_argument("Volume projection needs one uniform gravity contribution, without an empty-axis component");
    if(!src.gravity.empty())data->gravity={src.gravity[0].value.x,src.gravity[0].value.y,src.gravity[0].value.z};
    data->linear=solver.pressure.linear.pressure;
    data->gauge=solver.pressure.reference;
    FDM::validatePressureCorrectionConfig(solver.pressure);
    FDM::validateLinearSolverConfig(data->linear,"interface pressure");
    if(sections.planarFaces) {
        // SFM 只有格心。同一列格心容许无穷多组交替宽度，必须同时提供实际格面。
        auto& axes=data->planarFaces.emplace();
        for(int d=0;d<2;++d) {
            const auto name=d?"y":"x";
            const auto& values=sections.planarFaces->at(name);
            if(values.size()<3 || values.size()>std::size_t(std::numeric_limits<int>::max()))
                throw std::invalid_argument("mesh.planarFaces needs >=2 addressable cells per direction");
            auto& axis=axes[d];
            for(const auto& v:values) {
                const double x=finiteNumber(v,std::string("mesh.planarFaces.")+name);
                if(!axis.empty()) {
                    const double w=x-axis.back(),centre=axis.back()+.5*w;
                    if(!std::isfinite(w) || !(axis.back()<centre && centre<x))
                        throw std::invalid_argument("mesh.planarFaces needs strictly increasing finite faces with distinct centres");
                }
                axis.push_back(x);
            }
        }
        if(data->resolvedParcels)
            throw std::invalid_argument("Explicit planarFaces: resolved parcels need area-weighted allocation");
        if(config.particles && config.particles->quadratic())
            throw std::invalid_argument("Explicit planarFaces: quadraticSpline needs a nonuniform partition of unity and first moments");
        if(config.particles && config.particles->gasTransfer && config.particles->gasTransfer->symmetricPairing)
            throw std::invalid_argument("Explicit planarFaces: symmetricNearest requires a uniform lattice for canonical pairing distances");
        if(data->heightBend==InputData::HeightBend::ArcCorrected ||
           data->curvatureTransfer==InputData::CurvatureTransfer::VariationWeighted ||
           data->capillaryBalance==InputData::CapillaryBalance::ClosedSupport ||
           data->distanceNormal!=InputData::DistanceNormal::Unit)
            throw std::invalid_argument("Explicit planarFaces requires central or integratedArc heights, unit distance normals, arithmetic, cutLength, faceTrace or traceVariation curvature transfer and local, circulation or subcellCirculation capillary balance");
        if(data->wallTraction==InputData::WallTraction::LayeredShear ||
           data->interiorShear==InputData::InteriorShear::LayeredShear)
            throw std::invalid_argument("Layered shear needs a rectangular layer resistance on explicit planarFaces");
    }
    config.immiscible=std::move(data);
}
} // namespace SF::Binding
