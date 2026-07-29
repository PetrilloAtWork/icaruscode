/**
 * @file   TriggerSimulationOnGates_module.cc
 * @brief  Defines _art_ module `icarus::trigger::TriggerSimulationOnGates`.
 * @author Gianluca Petrillo (petrillo@slac.stanford.edu)
 * @date   March 27, 2021
 */


// ICARUS libraries
#include "icaruscode/PMT/Trigger/Algorithms/SlidingWindowPatternAlg.h"
#include "icaruscode/PMT/Trigger/Algorithms/WindowTopologyAlg.h" // WindowTopologyManager
#include "icaruscode/PMT/Trigger/Algorithms/WindowPatternConfig.h"
#include "icaruscode/PMT/Trigger/Algorithms/WindowPattern.h"
#include "icaruscode/PMT/Trigger/Algorithms/ApplyBeamGate.h"
#include "icaruscode/PMT/Trigger/Algorithms/BeamGateMaker.h"
#include "icaruscode/PMT/Trigger/Algorithms/TriggerTypes.h" // ADCCounts_t
#include "icaruscode/PMT/Trigger/Algorithms/details/TriggerInfo_t.h"
#include "icaruscode/PMT/Trigger/Algorithms/LVDSbitMaps.h"
#include "icaruscode/PMT/Trigger/Utilities/TriggerDataUtils.h" // FillTriggerGates()
#include "icaruscode/Decode/ChannelMapping/IICARUSChannelMap.h"
#include "icaruscode/Decode/ChannelMapping/IICARUSChannelMapProvider.h"
#include "icaruscode/Utilities/DetectorClocksHelpers.h" // makeDetTimings()...
#include "icaruscode/Utilities/CacheCounter.h" // util::CacheGuard
#include "icarusalg/Utilities/CommonChoiceSelectors.h" // util::TimeScale...
#include "icarusalg/Utilities/PlotSandbox.h"
#include "icarusalg/Utilities/ROOTutils.h" // util::ROOT
#include "icarusalg/Utilities/BinningSpecs.h"
#include "icarusalg/Utilities/FixedBins.h"
#include "icarusalg/Utilities/PassCounter.h"
#include "icarusalg/Utilities/mfLoggingClass.h"
#include "icarusalg/Utilities/ChangeMonitor.h" // ThreadSafeChangeMonitor
#include "icarusalg/Utilities/rounding.h" // icarus::ns::util::roundup()
#include "sbnobj/ICARUS/PMT/Trigger/Data/OpticalTriggerGate.h"
#include "sbnobj/Common/Trigger/ExtraTriggerInfo.h"
#include "sbnobj/Common/Trigger/BeamBits.h" // sbn::triggerSource, mask()...

// LArSoft libraries
#include "lardata/DetectorInfoServices/DetectorClocksService.h"
#include "larcore/Geometry/WireReadout.h"
#include "larcore/Geometry/Geometry.h"
#include "larcore/CoreUtils/ServiceUtil.h" // lar::providerFrom()
#include "lardataalg/DetectorInfo/DetectorTimings.h"
#include "lardataalg/DetectorInfo/DetectorClocksData.h"
#include "lardataalg/DetectorInfo/DetectorTimingTypes.h" // optical_tick...
#include "lardataalg/Utilities/quantities/spacetime.h" // microseconds, ...
#include "lardataalg/Utilities/intervals_fhicl.h" // microseconds from FHiCL
#include "larcorealg/Geometry/GeometryCore.h"
#include "larcorealg/CoreUtils/counter.h"
#include "larcorealg/CoreUtils/enumerate.h"
#include "larcorealg/CoreUtils/values.h" // util::const_values()
#include "larcorealg/CoreUtils/get_elements.h" // util::get_elements()
#include "larcorealg/CoreUtils/UncopiableAndUnmovableClass.h"
#include "larcorealg/CoreUtils/StdUtils.h" // util::to_string()
#include "lardataobj/Simulation/BeamGateInfo.h"
#include "lardataobj/RawData/TriggerData.h" // raw::Trigger
#include "lardataobj/RawData/OpDetWaveform.h" // raw::ADC_Count_t
#include "larcoreobj/SimpleTypesAndConstants/geo_types.h" // geo::CryostatID

// framework libraries
#include "art_root_io/TFileService.h"
#include "art_root_io/TFileDirectory.h"
#include "art/Framework/Services/Registry/ServiceHandle.h"
#include "art/Framework/Core/EDProducer.h"
#include "art/Framework/Core/ModuleMacros.h"
#include "art/Framework/Principal/Event.h"
#include "canvas/Utilities/InputTag.h"
#include "canvas/Utilities/Exception.h"
#include "messagefacility/MessageLogger/MessageLogger.h"
#include "fhiclcpp/types/Sequence.h"
#include "fhiclcpp/types/OptionalAtom.h"
#include "fhiclcpp/types/Atom.h"

// ROOT libraries
#include "TEfficiency.h"
#include "TH1F.h"
#include "TH2F.h"
#include "TGraph.h"

// C/C++ standard libraries
#include <ostream>
#include <algorithm> // std::fill(), std::any_of(), std::find()
#include <map>
#include <vector>
#include <iomanip> // std::setprecision()
#include <iterator> // std::make_move_iterator()
#include <memory> // std::make_unique()
#include <string>
#include <atomic>
#include <optional>
#include <functional> // std::mem_fn()
#include <utility> // std::pair<>, std::move()
#include <cmath> // std::ceil()
#include <cstddef> // std::size_t
#include <cassert>


//------------------------------------------------------------------------------
using namespace util::quantities::time_literals;


//------------------------------------------------------------------------------
namespace icarus::trigger { class TriggerSimulationOnGates; }
/**
 * @brief Simulates a sliding window trigger at specified gate times.
 * 
 * This module produces `raw::Trigger` objects each representing the outcome of
 * some trigger logic applied to discriminated optical detector input
 * ("trigger primitives").
 * The logic is applied to each event at multiple times, according to a list
 * of time intervals read from each event. In addition, the module finds all the
 * possible triggers _within_ each gate (honouring a configurable dead time).
 * 
 * The main purpose of this module is to simulate the trigger logic at times of
 * special interest, typically the times some track is believed to have crossed
 * the detector.
 * 
 * This module applies the configured window pattern to the input: the pattern
 * consists of a requirement on the main window and optional additional
 * requirements on the neighbouring windows. This module rebases the configured
 * pattern on each of the available windows, evaluates the requirement of the
 * pattern in that configuration, and decides whether those requirements are
 * met. The general trigger is considered passed if _any_ of the rebased
 * patterns satisfies the requirement at any time, and no special treatment is
 * performed in case multiple windows fulfil them, except that the trigger time
 * is driven by the earliest of the satisfied patterns.
 * 
 * A single trigger pattern is configured for each instance of the module,
 * while multiple input sets (e.g. with different discrimination thresholds)
 * can be processed on the same pattern by the same module instance.
 * Conversely, testing a different pattern requires the instantiation of a new
 * module.
 * 
 * 
 * Simulation timestamps
 * ----------------------
 * 
 * For completeness, this module attempts to produce absolute UTC timestamps
 * (as seconds from the UTC Epoch) for beam gate opening and trigger times.
 * The absolute reference that is taken is from the beam gate timestamp in
 * `sbn::ExtraTriggerInfo` from the data product configured in
 * `BeamGateTimestampFrom`, or, if that is not provided or otherwise invalid,
 * from the event time (`art::Event::time()`). This timestamp is defined to be
 * the same as the beam gate opening in electronics time as stored in the first
 * of the `raw::Trigger` objects with the same tag `BeamGateTimestampFrom`,
 * or, if that is not available, with the current beam gate time from
 * `detinfo::DetectorClocks::BeamGateTime()`.
 * All absolute timestamps are then converted from the electronics time points
 * using this definition. For example, the timestamp of a simulated trigger is
 * created after determining its electronics time, by subtracting the reference
 * beam gate time in electronics time and adding the reference beam gate
 * timestamp (both as defined in the previous paragraph).
 * 
 * 
 * 
 * Configuration
 * ==============
 * 
 * Run `lar --print-description TriggerSimulationOnGates` for a configuration
 * example and terse explanations (it will also include the full list of
 * available options for multiple choice parameters like `BeamGateReference`).
 * 
 * * `TriggerGatesTag` (input tag, _mandatory_): name of the module instance
 *     which produced the trigger primitives to be used as input; it must not
 *     include any instance name, as the instance names will be automatically
 *     added from `Thresholds` parameter.
 *     The typical trigger primitives used as input are LVDS discriminated
 *     output combined into trigger windows (e.g. from
 *     `icarus::trigger::SlidingWindowTrigger` module).
 * * `Thresholds` (list of names, mandatory): list of the discrimination
 *     thresholds to consider. A data product containing a digital signal is
 *     read for each one of the thresholds, and the tag of the data product is
 *     expected to be the instance name in this configuration parameter for the
 *     module label set in `TriggerGatesTag` (e.g. for a threshold of
 *     `"60"`, supposedly 60 ADC counts, and with `TriggerGatesTag` set to
 *     `"TrigSlidingWindows"`, the data product tag would be
 *     `TrigSlidingWindows:60`).
 * * `LVDSgatesTag` (string, default: empty): if non-empty, input tags will be
 *     created in the same way as for `TriggerGatesTag`, and the resulting
 *     data products will be used to fill the
 *     `sbn::ExtraTriggerInfo::CryostatInfo::LVDSstatus` information
 *     (see @ref TriggerSimulationOnGates_Output "Output data products").
 * * `KeepThresholdName` (flag, optional): by default, output data products have
 *     each an instance name according to their threshold (from the `Threshold`
 *     parameter), unless there is only one threshold specified. If this
 *     parameter is specified as `true`, the output data product always
 *     includes the threshold instance name, even when there is only one
 *     threshold specified. If this parameter is specified as `false`, if there
 *     is only one threshold the default behaviour (of not adding an instance
 *     name) is confirmed; otherwise, it is a configuration error to have this
 *     parameter set to `false`.
 * * `Pattern` (configuration table, mandatory): describes the sliding window
 *     pattern; the configuration format for a pattern is described under
 *     `icarus::trigger::ns::fhicl::WindowPatternConfig`.
 * * `BeamGates` (input tag, _mandatory_): the data product with the beam gates
 *     to run the simulation in;
 * * `BeamBits` (bitmask as 32-bit integral number, optional): bits to be set in
 *     the produced `raw::Trigger` objects. If omitted, bits are created from
 *     a `sbn::bits::triggerSource` mask reflecting the content of the input
 *     beam gate bits, which basically can distinguish only between BNB, NuMI
 *     and others, "unknown" (see also `daq::TriggerDecoder` tool).
 * * `BeamGateReference` (text, default: `BeamGate`): time reference of the
 *     input gates in the data product defined by `BeamGates`. By LArSoft
 *     standard, that is simulation time in Monte Carlo, which is mirrored in
 *     data by the hardware beam gate time (although the latter allows a margin
 *     around the beam spill opening a bit before neutrinos are expected).
 * * `TriggerOnTransition` (flag, default: `False`): if set, a trigger candidate
 *     is issued only when there is a transition from non-satisfying the trigger
 *     requirements to satisfying them. This implicitly excludes all candidates
 *     coming earlier than the beam gate opening. The default setting of `false`
 *     reflects ICARUS trigger behaviour until Run2 (included), when only the
 *     current status of the trigger was considered. The setting of `true`
 *     reflects the trigger from run `11649` on (and from Run3 on), which
 *     effectively removes the peak of triggers at the time of the opening of
 *     the beam gate.
 * * `DeadTime` (time, default: forever): when looking for sequences of
 *     triggers, ignore this much time after every trigger found. This applies
 *     only within each requested gate: a trigger at the very end of a gate
 *     will not suppress one at the beginning of the next one even if that is
 *     within the set dead time. If set to a very large value (as the default),
 *     only one trigger will be found per input gate.
 * * `TriggerInputDelay` (time, default: `0 ns`): fixed time it takes the input
 *     signal on the PMT waveform to get to the trigger logic evaluation.
 * * `FPGAoutputDelay` (time, default: `0 ns`): fixed time it takes FPGA to
 *     take a decision and freeze the tick count once the input is available.
 * * `TriggerOutputDelay` (time, default: `0 ns`): fixed time it takes to the
 *     hardware to propagate and timestamp the trigger time after FPGA decision.
 * * `FPGAtickCountOffset` (time, default: one trigger logic tick): additional
 *     offset on the time reported by `beamToTrigger` variables.
 * * `EmitEmpty` (flag, default: `true`): if set, each beam gate gets at least a
 *     trigger object, and if there is no trigger during a gate its trigger
 *     object will be marked by having no bit set. If unset, when there is no
 *     trigger in the gate, no trigger object will be produced, but the counts
 *     will still increase.
 * * `ExtraInfo` (flag, default: `false`): also produces a data product
 *     `sbn::ExtraTriggerInfo` with reduced information from the _first_ of the
 *     triggers from the _first_ of the gates. If the first gate did not trigger
 *     the object will have fields marked invalid.
 * * `BeamGateTimestampFrom` (input tag, default: none): if set, timestamps will
 *     be based on the beam gate timestamp from the `sbn::ExtraTriggerInfo` with
 *     the specified tag instead than the event time.
 * * `LVDSstatusDelay` (nanoseconds, default: `0`): when extraction of LVDS bits
 *     for `LVDSstatus` is requested (see
 *     @ref TriggerSimulationOnGates_Output "Output data products" section),
 *     save in the bits the state of the gates from `LVDSgatesTag` at the time
 *     the trigger conditions are met plus the delay specified in this
 *     parameter.
 * * `RetriggeringBit` (positive integer, default: `17`): the bit to set for all
 *     the triggers found after the first one within each gate. The value `0`
 *     represents the least significant bit; the default value is `17`, bit mask
 *     `0x20000`. Using a value larger than the size of the trigger bit field
 *     will disable this mark.
 * * `CryostatFirstBit` (positive integer, default: disabled): the bit to set
 *     for triggers from windows in cryostat 0; as many bits will be used as
 *     there are cryostats in the detector (thus, 2 for ICARUS). The value `0`
 *     represents the least significant bit. Using a value larger than the size
 *     of the trigger bit field (which is the default) will disable this mark.
 * * `TriggerTag` (input tag, optional): if specified, the absolute (UTC)
 *     trigger time will be extracted from the specified (presumably, hardware-)
 *     trigger information. Otherwise, the event time will be assumed to be the
 *     absolute trigger time (the trigger and beam times themselves are learnt
 *     from `DetectorClocks` service provider).
 * * `LogCategory` (string, default `TriggerSimulationOnGates`): name of
 *     category used to stream messages from this module into message facility.
 * 
 * An example job configuration is provided as
 * `simulate_sliding_window_trigger_icarus.fcl`.
 * 
 * 
 * Dependencies
 * =============
 * 
 * The following services are required:
 *  * `geo::Geometry`, passed to the algorithm to rebuild the windows.
 *  * `detinfo::DetectorClocksService` for timing translations.
 *  * `icarusDB::IICARUSChannelMap` if output of LVDS status is requested.
 *  * `art::TFileService` in principle for plots, but currently there is none
 *     (the service is required nonetheless).
 * 
 * 
 * Input data products
 * ====================
 * 
 * * `TriggerGatesTag` + `Thresholds`: input gate collections.
 * * `BeamGates` (`std::vector<sim::BeamGateInfo>`): the beam gate intervals
 *     to run the simulation on; one trigger result is produced and saved for
 *     each of the gates in this data product. By default the gates are
 *     interpreted following LArSoft convention for the simulation, with the
 *     times in nanoseconds and in
 *     @ref DetectorClocksSimulationTime "simulation time reference".
 *     The parameter `BeamGateReference` can change that interpretation.
 * * `LVDSgatesTag` + `Thresholds`: LVDS input gate collections (if LVDS status
 *     output is requested: see
 *     @ref TriggerSimulationOnGates_Output "Output data products" section).
 * * `BeamGateTimestampFrom` (`std::vector<raw::Trigger>`,
 *     `sbn::ExtraTriggerInfo`) currently used solely to get the beam gate time
 *     (both UTC timestamp and relative) to be used as absolute time reference
 *     in the output data products; if not specified, the event timestamp will
 *     be used as beam gate timestamp instead.
 * 
 * 
 * Output data products
 * =====================
 * 
 * @anchor TriggerSimulationOnGates_Output
 *
 * For each ADC threshold there will be an instance of the following:
 * 
 * * `std::vector<raw::Trigger>`:
 *     list of triggers fired according to the configured trigger definition;
 *     there is one collection (and data product) per ADC threshold, and the
 *     data product has the same instance name as the input data one, unless
 *     there is only one threshold (see `TriggerGatesTag`, `Thresholds` and
 *     `KeepThresholdName` configuration parameters);
 *     at least one trigger object is produced for each of the beam gates found
 *     in the input data product specified by the `BeamGates` parameter,
 *     unless `EmitEmpty` is set, in which case beam gates with no trigger fired
 *     will not contribute any object to the trigger collection.
 *     Each trigger object has the time stamp matching the time when the trigger
 *     criteria were satisfied, plus the fixed delay in the `TriggerOutputDelay`
 *     configuration parameter. All triggers feature the bits specified in
 *     `BeamBits` configuration parameter, with the following exceptions:
 *     if there was no trigger found, the bits will all be cleared; and if there
 *     was more than one trigger found in the same gate, all triggers except the
 *     first one (which all share the same ID) will have the `RetriggeringBit`
 *     set.
 *     Trigger and beam gate times are set in the current electronics time
 *     (defined by `DetectorClocksService`).
 * * `sbn::ExtraTriggerInfo` (if `ExtraInfo` configuration parameter is set):
 *     always present, and reflecting the triggers on the first beam gate: if a
 *     trigger fired in that beam gate, a _reduced_ version of
 *     `sbn::ExtraTriggerInfo` is provided; currently it is guaranteed to have:
 *     * `triggerTimestamp`: invalid timestamp if the trigger did not fire.
 *       Otherwise, the trigger timestamp is build from the beam gate timestamp
 *       (next field below).
 *     * `beamGateTimestamp`: if a `BeamGateTimestampFrom` tag is provided, the
 *       the value of this timestamp is taken from its
 *       `sbn::ExtraTriggerInfo::beamGateTimestamp`. If either the tag is not
 *       provided or the timestamp is not valid, the event time is used instead.
 *     * ` set accordingly to the relative time of the
 *       trigger vs. simulated beam gate opening, if the trigger happened.
 *       Otherwise, it will be set at the event time.
 *     * `sourceType`: interpreted according to the trigger bits of the input
 *       beam gate object, it may be `sbn::triggerSource::BNB`,
 *       `sbn::bits::triggerSource::NuMI` or `sbn::bits::triggerSource::Unknown`
 *       (note that in any case it's not left to its default value
 *       `sbn::bits::triggerSource::NBits`).
 *     * `triggerType`: majority type is always set.
 *     * `triggerLocationBits`: set to either cryostat east or west depending on
 *        where trigger was (bit mask for `sbn::bits::triggerLocation::CryoEast`
 *        or `sbn::bits::triggerLocation::CryoWest`).
 *     * `triggerID` and `triggerCount` match the trigger number in
 *       `raw::Trigger::TriggerNumber()`, except in case no trigger fired,
 *       in which case `triggerID` is `sbn::ExtraTriggerInfo::NoID` and
 *       `triggerCount` is `0`, both in their default values.
 *     * `gateID` and `gateCount` match the event number.
 *     * `cryostats`: information per cryostat:
 *         * `beamToTrigger`: time from when trigger logic starts being
 *           evaluated to when the time trigger conditions are met.
 *           This interval does not include the delays. The resolution of this
 *           time only reflects the digitized input resolution, without any
 *           quantization (e.g., from hardware clocks).
 *           Note that this has higher precision (and a different start value)
 *           than the result from ICARUS hardware.
 *         * `triggerLogicBits`: `sbn::bits::triggerLogic::PMTPairMajority` bit
 *           set if the first trigger is in this cryostat, all `0` otherwise.
 *         * `triggerCount`: number of triggers found in the gate. This is the
 *           actual number of triggers found, and there is no attempt to
 *           emulate the equivalent count in the hardware.
 *         * `LVDSstatus` (if `LVDSgatesTag` is set): state of each channel pair
 *           at trigger time. A data product tag derived from `LVDSgatesTag`
 *           configuration parameter is used to read the state of all PMT pairs.
 *           The state of each pair is evaluated at the tick of the emulated
 *           trigger time (without the `TriggerOutputDelay`) plus a specific
 *           freezing delay (from `LVDSstatusDelay` configuration parameter).
 *           This state is assigned to a "logic LVDS" bit according to the LVDS
 *           bit mapping read from `IICARUSChannelMap` service
 *           (see `icarus::trigger::LVDSbitMaps`).
 *   
 *     If the first gate did not emit a trigger, the object will be left
 *     default-constructed, noticeably with an invalid trigger timestamp
 *     (`sbn::ExtraTriggerInfo::NoTimestamp`). Note that there may be exceptions
 *     to this rule (for example, `triggerSource`, `beamGateTimestamp` and the
 *     gate counts described above). Also note that
 *     `sbn::ExtraTriggerInfo::isValid()`, bound to the source of the trigger,
 *     will return `true` even when there was no trigger firing.
 * 
 * 
 * ### Trigger bits in `raw::Trigger`
 * 
 * The trigger bits may be overridden by the `BeamBits` configuration parameter.
 * If they are not, the bits from an input "beam" gate will be used verbatim for
 * all the triggers within that gate.
 * 
 * On top of this base set of bits, this module may add a few additional bits.
 * 
 * The module can be configured so that multiple trigger objects are created for
 * a single input gate. In that case, the triggers after the first one may be
 * marked as "retriggering" by setting a bit whose position is determined by
 * `RetriggeringBit` configuration parameter.
 * 
 * In addition, the module can mark a trigger according to which cryostat it
 * originated from. The position of the bit for cryostat `0` is set by the
 * `CryostatFirstBit`, and the next cryostat(s) will follow in their order with
 * more significant bits.
 * 
 * For the options where a bit position can be specified, specifying a position
 * beyond the number of available bits effectively disables that option.
 * 
 * 
 * ### Trigger timing and delays
 * 
 * This module replicates the logic used by the hardware to provide a trigger
 * response, but it does not attempt to emulate the delays that occur in the
 * hardware. The trigger time is by default the instant when in the input
 * waveforms the conditions are met, assuming that their synchronization already
 * reflects the one on the hardware input.
 * 
 * The only allowance to the hardware timing is the option to add these _fixed_
 * delays:
 *  * The "input" delay (`TriggerInputDelay`) represents the time for signal
 *    input to gets to the trigger logic (mostly due to hardware discrimination
 *    and formation of LVDS signals). Tick counters start after this delay.
 *  * The "FPGA output" delay (`FPGAoutputDelay`) represents the time it takes
 *    the FPGA to evaluate a trigger response from the input.
 *    More in detail: after this delay, the trigger response (based on the
 *    activity at `TriggerInputDelay`, just before this delay started) is set in
 *    coincidence with the beam gate and the tick counters are frozen.
 *    The coincidence determines the time window the trigger is effectively
 *    evaluating the trigger in. This delay affects both the trigger (timestamp)
 *    and the `beamToTrigger` tick counters.
 *  * The "output" delay (`TriggerOutputDelay`) represents the time from when
 *    the trigger response is formed to when it is timestamped.
 *  * The tick count offset (`FPGAtickCountOffset`) represents the time from
 *    when the trigger response is formed to when the tick count is frozen,
 *    in addition to the minimum count. ICARUS hardware sets the first tick of
 *    the beam to `1` (equivalent to 25 ns).
 *  * LVDS "freezing" delay (`LVDSstatusDelay`) represents the time it takes to
 *    save the LVDS bits once the trigger has been decided. It is on top of the
 *    input of the trigger and the FPGA output, i.e. the value of this parameter
 *    should not include the trigger input and FPGA output delays above, which
 *    are already accounted for.
 * 
 * @note There is no fundamental reason for the freezing of the tick counters
 *       and the coincidence with the beam gate to happen at the same time.
 *       However, from our observed times, these two delays match.
 * 
 * The delays affect the output in the following way:
 *  * Beam gate times as stored are not affected by these delays at all.
 *  * **Trigger response is evaluated on a gate that is effectively delayed with
 *    respect to the requested "beam gate"** by the trigger input delay.
 *  * Trigger time (in electronics time) and timestamp include both the trigger
 *    input and output delays and the FPGA output delay.
 *  * `beamToTrigger` fields are affected by the trigger input and the FPGA
 *    output delays.
 *  * LVDS status is read at a time that includes the trigger input,
 *    the FPGA output and the LVDS freezing delays.
 * 
 * #### Calibrating the delays and the beam gate
 * 
 * Obtaining the values of the input and output delay from data is easy.
 * Using the data of a majority run and starting with this module set to nominal
 * beam gate from the hardware (typically from trigger fragment decoding) and
 * all delays set to zero:
 * 1. The total output delay (trigger plus FPGA) is the time between the beam
 *    gate opening and the earliest possible trigger; a statistics of a few
 *    hundred triggers may be needed to populate the early gate region with
 *    triggers, however this delay has been proven very stable, always around
 *    225 ns.
 * 2. The total delay (input + output) is the difference between the time of the
 *    emulated trigger and the time of the hardware trigger. A few tens of
 *    triggers are sufficient to clearly identify the value of this difference.
 * 3. The FPGA output delay is the residual shift in the distribution of
 *    `beamToTrigger` difference (hardware minus emulation) after setting the
 *    two delays above, which needs to be subtracted from the set trigger input
 *    delay. Note that this difference is affected by the rough discretization
 *    of the FPGA tick duration, so it is at some level ambiguous.
 * 
 * The LVDS freezing delay is instead more complicate, needing to compare the
 * hardware and emulated bits with different delays.
 * 
 * For neutrino simulation, provided that the appropriate PMT delays are
 * included in the PMT waveforms (e.g. `icarus::opdet::PMTsimulationAlg`
 * supports that), the fundamental delays from data should be still valid.
 * However, the alignment of the gate to the neutrino spill needs to be tuned to
 * reflect the one in data. The target can be measured from large distributions
 * of triggered events acquired when a neutrino beam was turned on: it is the
 * time from the first trigger (which in data has a delay of `TriggerInputDelay`
 * with respect to the opening of the beam gate) of the very first trigger from
 * neutrino that can be observed. This will be an estimation, the less rough the
 * more neutrino events are in the distribution.
 * While it is possible to calibrate the beam gate start to have that time point
 * at the correct position of the trigger time profile (i.e. trigger time minus
 * beam gate start time), simulation has information enough to predict it.
 * Most generators in LArSoft provide a "beam gate" (`sim::BeamGateInfo`) in
 * @ref DetectorClocksSimulationTime "simulation time scale". Relevant delays to
 * be taken into account include:
 * 1. The time it takes to the generated neutrino to get to the detector active
 *    volume. For example, some simulated BNB flux places neutrinos at
 *    simulation time 0 and at 20 metre upstream of the center of the detector,
 *    that is 11 metre from the beginning of the active volume, yielding ~35
 *    nanoseconds of delay.
 * 2. Fastest scintillation time and propagation of scintillation light to the
 *    PMT. This takes at best few nanoseconds and can be neglected.
 * 3. The time it takes to the scintillation photons at the PMT to be detected
 *    and converted into a signal on the waveform. This delay is provided
 *    channel by channel by `icarusDB::PMTTimingCorrections` service, and the
 *    average delay, depending on the run, was measured to be around 265 ns
 *    for ICARUS Run2.
 * 
 * Combining this information should give an appropriate shift to the gate.
 * For example, assuming that the neutrino excess starts 125 ns from the first
 * (cosmic ray) trigger in data, which is how ICARUS Run2 BNB gate was tuned,
 * the beam gate starting point should be the start of simulation time (`0`)
 * plus the three delays described above (300 ns in total) and minus the desired
 * "porch" in the gate before the neutrinos: 175 ns.
 * One way to adjust the gates is to create a `sim::BeamGateInfo` data product
 * using the module `icarus::trigger::FixBeamGateInfo`. Note that some beam
 * gates already provide a "porch"; their start time can be overridden to the
 * desired value, or offset compensating for the existing porch.
 * 
 * 
 * Trigger logic algorithm
 * ========================
 * 
 * @anchor TriggerSimulationOnGates_Algorithm
 * 
 * This section describes the trigger logic algorithm used in
 * `icarus::trigger::TriggerSimulationOnGates` and its assumptions.
 * Nevertheless, more up-to-date information can be found in
 * `SlidingWindowTrigger` module (for the combination of the LVDS signals into
 * window-wide gates) and in `icarus::trigger::SlidingWindowPatternAlg`,
 * which applies the configured pattern logic to the input.
 * 
 * The module receives as input a multi-level trigger gate for each of the
 * windows to be considered.
 * On the first input (i.e. the first event), that input is parsed to learn
 * the windows and their relative position from the input trigger gates.
 * This topology will be used to apply the configured patterns. On the following
 * events, their input is checked to confirm the compatibility of the
 * composition of its windows with the one from that first event (both aspects
 * are handled by an `icarus::trigger::WindowTopologyManager` object).
 * 
 * All multi-level gates are set in coincidence with the beam gate by
 * multiplying the multi-level and the beam gates. Because of this, trigger
 * gates are suppressed everywhere except than during the beam gate (see below).
 * The reference time for the beam gates is the time configured in
 * `DetectorClocks` service provider
 * (`detinfo::DetectorClocks::BeamGateTime()`).
 * 
 * The algorithm handles independently multiple trigger patterns.
 * On each input, each configured pattern is applied based on the window
 * topology. Each pattern describes a minimum level of the trigger
 * gate in the window, that usually means the number of LVDS signals in
 * coincidence at any given time ("majority"). A pattern may have requirements
 * on the neighbouring windows in addition to the main one. The pattern is
 * satisfied if all involved windows pass their specific requirements at the
 * same time (coincidence between windows).
 * Each pattern is applied in turn to each of the windows (which is the "main"
 * window). The neighborhood described in the pattern is applied with respect to
 * that main window. The trigger fires if one or more of the windows satisfy
 * the pattern, and the trigger time is the one of the earliest satisfied
 * pattern (more precisely, the earliest tick when the coincidence required
 * by that pattern is satisfied).* 
 * All windows in the detector are considered independently, but the supported
 * patterns may only include components in the same cryostat. Therefore,
 * triggers are effectively on a single cryostat.
 * An object of class `icarus::trigger::SlidingWindowPatternAlg` applies this
 * logic: see its documentation for the most up-to-date details.
 * 
 * Eventually, for each event there are as many different trigger responses as
 * how many different patterns are configured (`Patterns` configuration
 * parameter), _times_ how many ADC thresholds are provided in input,
 * configured in `Thresholds`.
 * 
 * 
 * Beam gates
 * -----------
 * 
 * A single instance of this module can perform the simulation on several beam
 * gates. The values of these beam gates are picked from the data product
 * specified in `BeamGates`, event by event. The specified beam gate times are
 * on beam gate time scale, i.e. their reference time `0` is the time of the
 * beam gate as known by `detinfo::DetectorClocks::BeamGateTime()`.
 * In case the same beam gate is desired for all events, an appropriate beam
 * gate data product can be produced by `icarus::trigger::WriteBeamGateInfo`
 * module.
 * With default settings, the trigger data product collection produced by this
 * module has the same number of entries as the beam gates in the data product,
 * and they match one-to-one. Configuration parameters `EmitEmpty` and
 * `DeadTime` may cause that correspondence to be broken.
 * 
 * Note that the actual gate the trigger is evaluated at is shifted with respect
 * to the "beam gate" by the trigger input delay.
 * 
 * 
 * Technical aspects of the module
 * --------------------------------
 * 
 * @anchor TriggerSimulationOnGates_Tech
 * 
 * This module does not build the trigger gates of the sliding windows, but
 * rather it takes them as input (see e.g. `SlidingWindowTrigger` module).
 * Window topology (size of the windows and their relations) is stored in
 * `icarus::trigger::WindowChannelMap` objects, and its construction is
 * delegated to `icarus::trigger::WindowTopologyAlg` (under the hood of the
 * `WindowTopologyManager` class) which learns it from the actual trigger gate
 * input rather than on explicit configuration. Pattern definitions and
 * configuration are defined in `icarus::trigger::WindowPattern` and
 * `icarus::trigger::ns::fhicl::WindowPatternConfig` respectively. Trigger
 * simulation is delegated to `icarus::trigger::SlidingWindowPatternAlg`.
 * 
 * 
 * @todo Plots need to be thought and implemented.
 * 
 */
class icarus::trigger::TriggerSimulationOnGates
  : public art::EDProducer
  , private lar::UncopiableAndUnmovableClass
{
  
  /// Type of trigger bits supported by `raw::Trigger`.
  using TriggerBits_t = decltype(std::declval<raw::Trigger>().TriggerBits());
  
  /// Number of bits supported by `raw::Trigger`.
  static constexpr std::size_t NTriggerBits = sizeof(TriggerBits_t) * 8U;
  
    public:
  
  using microseconds = util::quantities::intervals::microseconds;
  using nanoseconds = util::quantities::intervals::nanoseconds;
  
  
  // --- BEGIN Configuration ---------------------------------------------------
  struct Config {
    
    using Name = fhicl::Name;
    using Comment = fhicl::Comment;
    
    fhicl::Atom<art::InputTag> TriggerGatesTag {
      Name("TriggerGatesTag"),
      Comment("tag of the input trigger gate data product (no instance name)")
      };

    fhicl::Sequence<std::string> Thresholds {
      Name("Thresholds"),
      Comment("tags of the thresholds to consider")
      };

    fhicl::Atom<std::string> LVDSgatesTag {
      Name("LVDSgatesTag"),
      Comment(
        "data product to read LVDS state from (same rules as `TriggerGatesTag`)"
        ),
      "" // default
      };

    fhicl::OptionalAtom<bool> KeepThresholdName {
      Name("KeepThresholdName"),
      Comment
        ("add threshold to output product tag even with only one threshold")
      };

    icarus::trigger::ns::fhicl::WindowPatternTable Pattern {
      Name("Pattern"),
      Comment("trigger requirements as a trigger window pattern")
      };
 
    fhicl::Atom<art::InputTag> BeamGates {
      Name("BeamGates"),
      Comment("data product with all beam gates to run simulation into")
      };
    
    fhicl::OptionalAtom<std::uint32_t> BeamBits {
      Name("BeamBits"),
      Comment("bits to be set in the trigger object as beam identifier")
      };

    fhicl::Atom<util::TimeScale> BeamGateReference {
      Name{ "BeamGateReference" },
      Comment{
        "time scale the beam gates refer to ("
        + TimeScaleSelector.optionListString() + ")"
        },
      util::TimeScale::BeamGate
      };
    
    fhicl::Atom<bool> EmitEmpty {
      Name("EmitEmpty"),
      Comment("produce a trigger object even for gates with no firing trigger"),
      true
      };

    fhicl::Atom<bool> ExtraInfo {
      Name("ExtraInfo"),
      Comment("produce a sbn::ExtraTriggerInfo object our of the first gate"),
      false
      };

    fhicl::Atom<bool> TriggerOnTransition {
      Name("TriggerOnTransition"),
      Comment("only emit triggers on the first tick the requirements are met"),
      false
      };

    fhicl::Atom<art::InputTag> BeamGateTimestampFrom {
      Name("BeamGateTimestampFrom"),
      Comment("data product to use the beam gate timestamp of (optional)"),
      art::InputTag{}
      };

    fhicl::Atom<nanoseconds> DeadTime {
      Name("DeadTime"),
      Comment("veto time after each trigger found"),
      std::numeric_limits<nanoseconds>::max()
      };
    
    fhicl::Atom<nanoseconds> TriggerInputDelay {
      Name("TriggerInputDelay"),
      Comment("delay on trigger input, shifting the evaluation gate"),
      0_ns // default
      };
    
    fhicl::Atom<nanoseconds> FPGAoutputDelay {
      Name("FPGAoutputDelay"),
      Comment("FPGA output delay, adding to trigger time and FPGA tick count"),
      0_ns // default
      };
    
    fhicl::Atom<nanoseconds> TriggerOutputDelay {
      Name("TriggerOutputDelay"),
      Comment("trigger tagging delay, added to the trigger times"),
      0_ns // default
      };
    
    fhicl::OptionalAtom<nanoseconds> FPGAtickCountOffset {
      Name("FPGAtickCountOffset"),
      Comment("additional offset on the FPGA tick count")
      };
    
    fhicl::Atom<nanoseconds> LVDSstatusDelay {
      Name("LVDSstatusDelay"),
      Comment("delay to freeze LVDS state bits, added to the trigger times"),
      0_ns // default
      };
    
    fhicl::Atom<unsigned int> RetriggeringBit {
      Name("RetriggeringBit"),
      Comment(
        "number of the bit to set for triggers from retriggering (< "
        + std::to_string(NTriggerBits) + ")"),
      17U
      };
    
    fhicl::Atom<unsigned int> CryostatFirstBit {
      Name("CryostatFirstBit"),
      Comment(
        "number of the bit to set for triggers from the first cryostat (< "
        + std::to_string(NTriggerBits) + ")"),
      NTriggerBits
      };
    
    fhicl::Atom<nanoseconds> TriggerLogicTick {
      Name("TriggerLogicTick"),
      Comment("duration of a tick for the trigger logic hardware"),
      25_ns
      };
    
    fhicl::Atom<double> EventTimeBinning {
      Name("EventTimeBinning"),
      Comment("binning for the trigger time plot [second]"),
      300 // 5 minutes
      };
    
    fhicl::OptionalAtom<art::InputTag> TriggerTag {
      Name("TriggerTag"),
      Comment("data product to extract the absolute time references from")
      };
    
    fhicl::Atom<std::string> LogCategory {
      Name("LogCategory"),
      Comment("name of the category used for the output"),
      "TriggerSimulationOnGates" // default
      };
    
  }; // struct Config

  using Parameters = art::EDProducer::Table<Config>;
  // --- END Configuration -----------------------------------------------------


  // --- BEGIN Constructors ----------------------------------------------------
  explicit TriggerSimulationOnGates(Parameters const& config);

  // --- END Constructors ------------------------------------------------------


  // --- BEGIN Framework hooks -------------------------------------------------

  /// Initializes the plots.
  virtual void beginJob() override;
  
  /// Updates time-dependent caches.
  virtual void beginRun(art::Run&) override;
    
  /// Runs the simulation and saves the results into the _art_ event.
  virtual void produce(art::Event& event) override;
  
  /// Prints end-of-job summaries.
  virtual void endJob() override;
  
  // --- END Framework hooks ---------------------------------------------------
  
  
    private:
  
  // for convenience:
  using OpticalTriggerGateData_t = icarus::trigger::OpticalTriggerGateData_t;
  using optical_tick = detinfo::timescales::optical_tick;
  using optical_time_ticks = detinfo::timescales::optical_time_ticks;
  using electronics_time = detinfo::timescales::electronics_time;
  
  using FPGAtick_t = std::ptrdiff_t; ///< Type for a FPGA tick number.
  
  /// Information about the input for a single threshold.
  struct InputInfo_t {
    art::InputTag triggerGatesTag; ///< Gates for trigger response evaluation.
    art::InputTag LVDSgatesTag; ///< Original gates for LVDS state saving.
  };
  
  using TriggerInfo_t = details::TriggerInfo_t; ///< Type alias.
  
  /// Data structure to communicate internally a trigger response.
  using WindowTriggerInfo_t
    = icarus::trigger::SlidingWindowPatternAlg::AllTriggerInfo_t;
  
  /// Event-level information.
  struct EventAux_t {
    std::uint64_t absTime;         ///< Event time as UTC timestamp [ns]
    unsigned int event;            ///< Event number.
    electronics_time relTime;      ///< Same as `time` but in electronics scale.
    electronics_time triggerTime;  ///< Time of hardware trigger.
    electronics_time beamGateTime; ///< Time of hardware beam gate.
  };

  /// Content for future histograms, binned.
  using BinnedContent_t = icarus::ns::util::FixedBins<double>;
  
  /// All information needed to generate plots for a specific threshold.
  struct ThresholdPlotInfo_t {
    BinnedContent_t eventTimes;
    BinnedContent_t HWtrigTimeVsBeam;
    BinnedContent_t triggerTimesVsHWtrig;
    BinnedContent_t triggerTimesVsBeam;
  };
  
  /// Type of list of gates to simulate trigger into.
  using BeamGates_t = std::vector<sim::BeamGateInfo>;
  
  
  /// Type for all PMT pair bits, per cryostat and per PMT wall.
  using LVDSbitArrays_t = std::array<
    std::array<std::uint64_t, sbn::ExtraTriggerInfo::MaxWalls>,
    sbn::ExtraTriggerInfo::MaxCryostats
    >;
  
  
  /// Utility to carry beam bits along with the beam gates.
  struct ApplyBeamGateClassWithBits: icarus::trigger::ApplyBeamGateClass {
    sbn::triggerSourceMask source; ///< Where trigger will look to come from.
  };
  
  
  using PlotSandbox_t = icarus::ns::util::PlotSandbox<art::TFileDirectory>;
  
  // --- BEGIN Configuration variables -----------------------------------------
  
  /// Name of ADC thresholds to read, and the input connected to their data.
  std::map<std::string, InputInfo_t> fInputInfo;
  
  /// Configured sliding window requirement pattern.
  WindowPattern const fPattern;
  
  art::InputTag const fBeamGateTag; ///< Data product of beam gates to simulate.
  
  util::TimeScale const fBeamGateReference; ///< Reference time of beam gates.
  
  /// Bits for the beam gate being simulated.
  std::optional<std::uint32_t> fBeamBits;
  
  /// Whether to produce trigger objects for gates without triggers.
  bool const fEmitEmpty;
  
  bool const fExtraInfo; ///< Whether to produce a `sbn::ExtraTriggerInfo`.
  
  art::InputTag const fBeamGateTimestampFrom; ///< Tag for beam gate timestamp.
  
  nanoseconds const fTriggerLogicTick; ///< Trigger logic hardware tick.
  
  /// Whether to trigger only the moment requirements are met.
  bool const fTriggerOnTransition;
  
  nanoseconds const fDeadTime; ///< Veto time after a trigger in a gate.
  
  nanoseconds const fTriggerInputDelay; ///< Delay of input w.r.t. beam gate.
  nanoseconds const fFPGAoutputDelay; ///< Delay of FPGA trigger output.
  nanoseconds const fTriggerOutputDelay; ///< Delay of trigger evaluation.
  
  nanoseconds const fFPGAtickCountOffset; ///< Offset on FPGA tick count.
  nanoseconds const fLVDSstatusDelay; ///< Delay to freeze LVDS state bits.
  
  /// Bit mask set for triggers after the first one in a gate.
  TriggerBits_t const fRetriggeringMask;
  
  TriggerBits_t const fCryostatZeroMask; ///< Bit mask for cryostat `0`.
  
  double const fEventTimeBinning; ///< Trigger time plot binning [s]
  
  /// Source of absolute event time (empty: from service).
  art::InputTag const fTriggerTag;
  
  /// Message facility stream category for output.
  std::string const fLogCategory;
  
  bool const fSaveLVDSbits; ///< Whether we need to save LVDS state.
  
  // --- END Configuration variables -------------------------------------------
  
  
  // --- BEGIN Service variables -----------------------------------------------

  /// ROOT directory where all the plots are written.
  art::TFileDirectory fOutputDir;

  /// PMT channel mapping service provider.
  icarusDB::IICARUSChannelMapProvider const* fChannelMap = nullptr;
  
  ///< Tracks the cache of `IICARUSChannelMapProvider`.
  util::CacheGuard fChannelMapCacheGuard;
  
  // --- END Service variables -------------------------------------------------

  
  // --- BEGIN Internal variables ----------------------------------------------
  
  FPGAtick_t const fFPGAticksSkippedAfterTrigger;
  
  /// Output data product instance names (same order as `fInputInfo`).
  std::vector<std::string> fOutputInstances;
  
  /// Mapping of each sliding window with location and topological information.
  // mutable = not thread-safe
  mutable icarus::trigger::WindowTopologyManager fWindowMapMan;
  
  /// Pattern algorithm.
  std::optional<icarus::trigger::SlidingWindowPatternAlg> fPatternAlg;
  
  /// Cached LVDS bit mappings (`optional` because needs reinitialization).
  std::optional<icarus::trigger::LVDSbitMaps> fLVDSmaps;
  
  /// All plots in one practical sandbox.
  PlotSandbox_t fPlots;
  
  /// Proto-histogram information in a convenient packet; event-wide.
  ThresholdPlotInfo_t fEventPlotInfo;
  
  /// Proto-histogram information in a not-so-practical array; per threshold.
  std::vector<ThresholdPlotInfo_t> fThresholdPlots;

  ///< Count of fired triggers, per threshold.
  std::vector<std::atomic<unsigned int>> fTriggerCount;
  std::atomic<unsigned int> fTotalGates { 0U }; ///< Count of opened gates.
  
  // for convenience
  static util::StandardSelectorFor<util::TimeScale> const TimeScaleSelector;

  // --- END Internal variables ------------------------------------------------
  

  // --- BEGIN --- Plot infrastructure -----------------------------------------
  
  /// @brief Initializes the full set of plots (all ADC thresholds).
  void initializePlots();
  
  /// Creates summary plots from proto-histogram data.
  void finalizePlots();
  
  /// Creates in `plots` sandbox all plots for threshold `threshold` from data
  /// in `plotInfo`.
  void makeThresholdPlots(
    std::string const& threshold,
    PlotSandbox_t& plots,
    ThresholdPlotInfo_t const& plotInfo
    );
  
  /// Creates in the main sandbox all event-wide plots.
  void makeEventPlots();
  
  /// Fills event-wide plots.
  void plotEvent(
    art::Event const& event, detinfo::DetectorTimings const& detTimings,
    std::vector<sim::BeamGateInfo> const& gates
    );
  
  /// Fills the plots for threshold index `iThr` with trigger information.
  void plotTriggerResponse(
    std::size_t iThr, std::string const& thrTag,
    std::vector<WindowTriggerInfo_t> const& triggerInfos,
    detinfo::DetectorTimings const& detTimings
    );
  
  // --- END ----- Plot infrastructure -----------------------------------------
  
  /**
   * @brief Performs the simulation for the specified ADC threshold.
   * @param event _art_ event to read data from and put results into
   * @param detTimings detector clocks service provider proxy
   * @param beamGates list of all beam gates to evaluate
   * @param iThr index of the threshold in the configuration
   * @param thr value of the threshold (ADC counts)
   * @param firstTriggerNumber the next unassigned trigger number
   * @return the trigger response information
   * 
   * For the given threshold, the simulation of the configured trigger is
   * performed.
   * The input data is read from the event (the source tag is from the module
   * configuration), simulation is performed, auxiliary plots are drawn and
   * a `raw::Trigger` collection is stored into the event.
   * 
   * The return value contains one trigger list per gate. Depending on the
   * configuration (and especially `fDeadTime`), one gate may be any number of
   * triggers, including none.
   * 
   * The simulation itself is performed by the `fPatternAlg` algorithm.
   */
  std::vector<std::vector<WindowTriggerInfo_t>> produceForThreshold(
    art::Event& event,
    detinfo::DetectorTimings const& detTimings,
    std::vector<sim::BeamGateInfo> const& beamGates,
    std::size_t const iThr, std::string const& thrTag,
    unsigned int firstTriggerNumber
    );
  
  /**
   * @brief Returns all the triggers from `gates` within the `beamGate`.
   * @param beamGate the gate where to look for trigger
   * @param gates the trigger gates from all the windows needed in the pattern
   * @param detTimings detector timings helper
   * @return information about all the triggers found
   * 
   * The `beamGate` is interpreted according to the configured beam gate
   * reference time scale.
   * Each trigger is filled as described in `findFirstTrigger()`. In particular,
   * the trigger tick is the tick when the requirements where met, and because
   * of the trigger input delay it can be earlier than the beam gate opening
   * time. The tick count does not include the effect of the FPGA delay.
   */
  std::vector<WindowTriggerInfo_t> findTriggers(
    sim::BeamGateInfo const& beamGate,
    icarus::trigger::SlidingWindowPatternAlg::TriggerGates_t const& gates,
    detinfo::DetectorTimings const& detTimings
    ) const;
  
  /**
   * @brief Returns the first trigger in the specified gate.
   * @param start time start for the gate, in optical ticks
   * @param stop time end for the gate, in optical ticks
   * @param gates the trigger gates from all the windows needed in the pattern
   * @param detTimings detector timings helper
   * @return information about the first time trigger requirements were met
   * 
   * The time of the trigger is specified as optical tick on the (discriminated)
   * waveform where the requirement was met: it does not include any additional
   * delay.
   */
  WindowTriggerInfo_t findFirstTrigger(
    optical_tick start, optical_tick stop,
    icarus::trigger::SlidingWindowPatternAlg::TriggerGates_t const& gates,
    detinfo::DetectorTimings const& detTimings
    ) const;
  
  /**
   * @brief Converts the trigger information into trigger objects.
   * @param detTimings detector clocks service provider proxy
   * @param beamGate beam gate used for the evaluation (in beam gate time scale)
   * @param eventInfo event-wide information to be transferred to trigger data
   * @param triggerNumber the "unique" number to assign to this trigger
   * @param info the information about the fired triggers
   * @return objects with all the trigger information encoded
   * 
   * The triggers described by `info` are encoded into `raw::Trigger` objects.
   * If no trigger is present, one object may be made up depending of the
   * value configured in `fEmitEmpty`.
   * A `sbn::ExtraTriggerInfo` object is also returned representing the first
   * trigger in the beam gate (see the
   * @ref TriggerSimulationOnGates_Output "Output section of module documentation"
   * for details).
   */
  std::pair<std::vector<raw::Trigger>, sbn::ExtraTriggerInfo>
  triggerInfoToTriggerData(
    detinfo::DetectorTimings const& detTimings,
    sim::BeamGateInfo const& beamGate,
    EventAux_t const& eventInfo,
    unsigned int triggerNumber, std::vector<WindowTriggerInfo_t> const& info,
    std::vector<OpticalTriggerGateData_t> const* PMTpairGates
    ) const;
  
  /// Converts trigger bits from `beamInfo` into a `sbn::triggerSourceMask`.
  static sbn::triggerSourceMask makeTriggerBits
    (sim::BeamGateInfo const& beamInfo);
  
  /// Converts a `sim::BeamType_t` value into a `sbn::bits::triggerSource` one.
  static sbn::triggerSource beamTypeToTriggerSource(sim::BeamType_t beamType);
  
  /// Converts a cryostat ID into a bitmask pointing to that cryostat.
  static sbn::bits::triggerLocationMask cryoIDtoTriggerLocation
    (geo::CryostatID const& cid);
  
  /// Builds the PMT pair words from the status of the `gates` at `triggerTick`.
  LVDSbitArrays_t extractLVDSstatus(
    optical_tick triggerTick,
    std::vector<OpticalTriggerGateData_t> const& PMTgates
    ) const;
  
  /// Returns whether the `gate` channel list completely matches `channels`.
  static bool matchChannelList(
    OpticalTriggerGateData_t const& gate,
    std::vector<raw::Channel_t> const& channels
    );
  
  /// Returns a map from channel number to pointer to the gate covering it.
  static std::vector<OpticalTriggerGateData_t const*> makeGateMap
    (std::vector<OpticalTriggerGateData_t> const& gates);
  
  
  /// Prints the summary of fired triggers on screen.
  void printSummary() const;
  
  
  /**
   * @brief Converts a time into electronics time scale.
   * @param Time type of the time to be converted
   * @param time the time to be converted
   * @param detTimings detector timings helper
   * @return `time` in electronics time scale
   * 
   * `Time` can be either a time point on a set scale, or a time without a scale
   * (e.g. a `util::quantities::nanosecond`). In the latter case, its value is
   * assumed to be on the time scale configured in `fBeamGateReference`.
   * The `time` is converted from its assigned scale into the electronics time
   * scale.
   */
  template <typename Time>
  electronics_time toElectronicsTime
    (Time time, detinfo::DetectorTimings const& detTimings) const;
  
  /**
   * @brief Converts a value on a time scale into beam gate time.
   * @tparam Time the type of time (and timescale) being converted
   * @param time the time to be converted
   * @param detTimings detector timings helper
   * @return delay from the start of beam gate opening time to `time`
   */
  template <typename Time>
  nanoseconds toBeamGateTime
    (Time time, detinfo::DetectorTimings const& detTimings) const;
  
  
  /// Creates and returns a 1D histogram filled with `binnedContent`.
  TH1* makeHistogramFromBinnedContent(
    PlotSandbox_t& plots,
    std::string const& name, std::string const& title,
    BinnedContent_t const& binnedContent
    ) const;
  
  
  /// Returns the amount of FPGA ticks configured to be skipped after a trigger.
  FPGAtick_t skipTicksAfterTrigger() const;
  
  //@{
  /// Returns the time of the event in seconds from The Epoch.
  static double eventTimestampInSeconds(art::Timestamp const& time);
  static double eventTimestampInSeconds(art::Event const& event);
  //@}
  
  
  /**
   * @brief Converts a time into an absolute UTC timestamp.
   * @param t time to convert, in electronics time scale
   * @param eventInfo information from the event (only trigger times are used)
   * @return the timestamp in UTC [ns]
   * 
   * This method translates the specified time `t` from electronics time into
   * an absolute UTC timestamp. It bridges between the two scales by comparing
   * the same time point (the hardware trigger) in the UTC and electronics time
   * scales; this information is expected to be part of the `eventInfo` content,
   * in `EventAux_t::time` and `EventAux_t::triggerTime` respectively.
   */
  std::uint64_t electronicsTimeToTimestamp
    (electronics_time t, EventAux_t const& eventInfo) const;
  
  /// Fills an `EventAux_t` from the information found in the argument.
  EventAux_t extractEventInfo
    (art::Event const& event, detinfo::DetectorTimings const& detTimings) const;
  
  /// Converts a standard _art_ timestamp into an UTC time [ns]
  static std::uint64_t TimestampToUTC(art::Timestamp const& ts);
  
  /// Returns the ID of the cryostat the specified window belongs to.
  static geo::CryostatID WindowCryostat
    (icarus::trigger::WindowChannelMap::WindowInfo_t const& winfo)
    { return winfo.composition.cryoid; }

  /// Returns `defModule` with instance name replaced by `thresholdStr`.
  static art::InputTag makeTag
    (art::InputTag const& defModule, std::string const& thresholdStr);
  
  /// Returns a string with the timestamp value in nanoseconds.
  static std::string timestampToStr(std::uint64_t timestamp);
  
}; // icarus::trigger::TriggerSimulationOnGates



//------------------------------------------------------------------------------
//--- Implementation
//------------------------------------------------------------------------------
namespace {
  
  /// Moves all the elements of `src` to the end of `dest`.
  /// The status of `src` after the call is undefined but destroyable.
  template <typename DestColl, typename SrcColl>
  DestColl& append(DestColl& dest, SrcColl&& src) {
    using std::begin, std::end;
    dest.insert(end(dest),
      std::make_move_iterator(begin(src)), std::make_move_iterator(end(src))
      );
    return dest;
  } // append()
  
  // ---------------------------------------------------------------------------
  
  /// Adds the numbers avoiding overflow. Only really safe if `T` == `U`.
  template <typename T, typename U, typename... Others>
  T cappedSum(T a, U&& b, Others&&... others) {
    
    static constexpr T max = std::numeric_limits<T>::max();
    
    auto const max_d = max - a;
    a = (b > max_d)? max: a + b;
    
    if constexpr(sizeof...(Others) > 0) {
      return cappedSum(a, std::forward<Others>(others)...);
    }
    else {
      return a;
    }
  } // cappedSum()
  
  
  // ---------------------------------------------------------------------------
  template <typename T>
  constexpr T bitMask(std::size_t i) {
    constexpr std::size_t nBits = sizeof(T) * 8;
    return (i >= nBits)? T{ 0 }: T{ 1 } << i;
  } // bitMask()
  
  
  // ---------------------------------------------------------------------------
  /// Utility to round and convert times to clock ticks.
  template <typename Tick = std::ptrdiff_t>
  class DiscreteTime {
    
      public:
    using Tick_t = Tick; ///< Type of tick number.
    
    using nanoseconds = util::quantities::intervals::nanoseconds;
  using electronics_time = detinfo::timescales::electronics_time;
    
    constexpr DiscreteTime(
      detinfo::DetectorTimings const& detTimings,
      nanoseconds tickDuration, electronics_time refTime = { 0_ns },
      double relOffset = 0.0
      )
      : fDetTimings{ detTimings }
      , fInTickOffset{ relOffset * fTickDuration }
      , fRefTime{ refTime + fInTickOffset }, fTickDuration{ tickDuration }
      { assert((relOffset >= 0.0) && (relOffset < 1.0)); }
    
    constexpr electronics_time refTime() const { return fRefTime-fInTickOffset; }
    constexpr nanoseconds tickDuration() const { return fTickDuration; }
    
    constexpr double fractTick(electronics_time time) const
      { return (time - fRefTime) / fTickDuration; }
    constexpr Tick_t floorTick(electronics_time time) const
      { return static_cast<Tick_t>(std::floor(fractTick(time))); }
    constexpr Tick_t ceilTick(electronics_time time) const
      { return static_cast<Tick_t>(std::ceil(fractTick(time))); }
    
    template <typename T>
    constexpr Tick_t toTick(T t) const
      { return floorTick(fDetTimings.toElectronicsTime(t)); }
    
    template <typename T>
    constexpr electronics_time toTime(T t) const
      { 
        if constexpr(isTick<T>()) { return fRefTime + t * fTickDuration; }
        else return toTime(toTick(t));
      }
    
      private:
    
    detinfo::DetectorTimings const& fDetTimings;
    
    nanoseconds const fInTickOffset;
    electronics_time const fRefTime; // already includes the in-tick offset
    nanoseconds const fTickDuration;
    
    template <typename T>
    static constexpr bool isElecTime()
      { return std::is_same_v<std::decay_t<T>, electronics_time>; }
    template <typename T>
    static constexpr bool isTick() { return std::is_convertible_v<T, Tick_t>; }
    
  }; // DiscreteTime

  //----------------------------------------------------------------------------
  /// Sadly, adding an offset to a tick is quite more complicate than it should.
  template <typename Tick>
  constexpr Tick incrementTick(Tick tick, typename Tick::value_t offset = 1) {
    using TickInterval_t = typename Tick::interval_t;
    return tick + TickInterval_t{ offset };
  }
  
  
  //----------------------------------------------------------------------------

} // local namespace


//------------------------------------------------------------------------------
//---  icarus::trigger::TriggerSimulationOnGates
//------------------------------------------------------------------------------
util::StandardSelectorFor<util::TimeScale> const
icarus::trigger::TriggerSimulationOnGates::TimeScaleSelector;


//------------------------------------------------------------------------------
icarus::trigger::TriggerSimulationOnGates::TriggerSimulationOnGates
  (Parameters const& config)
  : art::EDProducer       (config)
  // configuration
  , fPattern              (config().Pattern())
  , fBeamGateTag          (config().BeamGates())
  , fBeamGateReference    (config().BeamGateReference())
  , fBeamBits             (config().BeamBits())
  , fEmitEmpty            (config().EmitEmpty())
  , fExtraInfo            (config().ExtraInfo())
  , fBeamGateTimestampFrom(config().BeamGateTimestampFrom())
  , fTriggerLogicTick     (config().TriggerLogicTick())
  , fTriggerOnTransition  (config().TriggerOnTransition())
  , fDeadTime             (config().DeadTime())
  , fTriggerInputDelay    (config().TriggerInputDelay())
  , fFPGAoutputDelay      (config().FPGAoutputDelay())
  , fTriggerOutputDelay   (config().TriggerOutputDelay())
  , fFPGAtickCountOffset  (config().FPGAtickCountOffset().value_or(fTriggerLogicTick))
  , fLVDSstatusDelay      (config().LVDSstatusDelay())
  , fRetriggeringMask     (bitMask<TriggerBits_t>(config().RetriggeringBit()))
  , fCryostatZeroMask     (bitMask<TriggerBits_t>(config().CryostatFirstBit()))
  , fEventTimeBinning     (config().EventTimeBinning())
  , fTriggerTag           (config().TriggerTag().value_or(art::InputTag{}))
  , fLogCategory          (config().LogCategory())
  , fSaveLVDSbits         (fExtraInfo && !config().LVDSgatesTag().empty())
  // services
  , fOutputDir (*art::ServiceHandle<art::TFileService>())
  , fChannelMapCacheGuard{ "PMT" } // track the PMT cache only
  // internal and cached
  , fFPGAticksSkippedAfterTrigger{ skipTicksAfterTrigger() }
  , fWindowMapMan
    { *lar::providerFrom<geo::Geometry>(),
      art::ServiceHandle<geo::WireReadout const>()->Get(),
      fLogCategory + "_WindowMapManager" }
  , fPlots(
     fOutputDir, "", "requirement: " + fPattern.description()
    )
  , fEventPlotInfo{
        BinnedContent_t{ fEventTimeBinning }  // eventTimes
      , BinnedContent_t{                      // HWtrigTimeVsBeam
          fTriggerLogicTick.convertInto
            <detinfo::timescales::trigger_time::interval_t>().value()
        }
      , BinnedContent_t{                      // triggerTimesVsHWtrig
          fTriggerLogicTick.convertInto
            <detinfo::timescales::trigger_time::interval_t>().value()
        }
      , BinnedContent_t{                      // triggerTimesVsBeam
          fTriggerLogicTick.convertInto
            <detinfo::timescales::trigger_time::interval_t>().value()
        }
    }
{
  
  //
  // more complex parameter parsing
  //
  art::InputTag const& discrModuleTag = config().TriggerGatesTag();
  art::InputTag const& LVDSmoduleTag = config().LVDSgatesTag();
  for (std::string const& threshold: config().Thresholds()) {
    InputInfo_t inputInfo;
    inputInfo.triggerGatesTag = makeTag(discrModuleTag, threshold);
    if (!LVDSmoduleTag.empty())
      inputInfo.LVDSgatesTag = makeTag(LVDSmoduleTag, threshold);
    fInputInfo[threshold] = std::move(inputInfo);
  } // for
  
  // initialization of a vector of atomic is not as trivial as it sounds...
  fTriggerCount = std::vector<std::atomic<unsigned int>>(fInputInfo.size());
  std::fill(fTriggerCount.begin(), fTriggerCount.end(), 0U);
  
  if (fTriggerLogicTick <= 0_ns) {
    throw art::Exception{ art::errors::Configuration }
      << "Trigger logic tick must be larger than 0.\n";
  }

  //
  // input data declaration
  //

  // trigger primitives
  for (InputInfo_t const& inputInfo: util::const_values(fInputInfo)) {
    icarus::trigger::TriggerGateReader<>{ inputInfo.triggerGatesTag }
      .declareConsumes(consumesCollector());
    if (fSaveLVDSbits) {
      icarus::trigger::TriggerGateReader<>{ inputInfo.LVDSgatesTag }
        .declareConsumes(consumesCollector());
    }
  } // for
  
  consumes<std::vector<sim::BeamGateInfo>>(fBeamGateTag);
  
  if (!fBeamGateTimestampFrom.empty()) {
    consumes<std::vector<raw::Trigger>>(fBeamGateTimestampFrom);
    consumes<sbn::ExtraTriggerInfo>(fBeamGateTimestampFrom);
  }
  
  //
  // output data declaration
  //
  // keepThresholdName is true if we write instance name in output data products
  bool const keepThresholdName
    = config().KeepThresholdName().value_or(config().Thresholds().size() > 1);
  if (!keepThresholdName && (config().Thresholds().size() > 1)) {
    throw art::Exception(art::errors::Configuration)
      << config().KeepThresholdName.name()
      << " can be set to `true` only when a single threshold is specified ("
      << config().Thresholds.name() << " has " << config().Thresholds().size()
      << ")";
  }
  
  for (InputInfo_t const& inputInfo: util::const_values(fInputInfo)) {
    std::string const outputInstance
      = keepThresholdName? inputInfo.triggerGatesTag.instance(): "";
    produces<std::vector<raw::Trigger>>(outputInstance);
    if (fExtraInfo) produces<sbn::ExtraTriggerInfo>(outputInstance);
    fOutputInstances.push_back(outputInstance);
  }
  
  //
  // service access
  //
  if (fSaveLVDSbits) {
    try {
      fChannelMap
        = art::ServiceHandle<icarusDB::IICARUSChannelMap>()->provider();
    }
    catch (art::Exception const& e) { // print a more verbose error message
      if (e.categoryCode() == art::errors::ServiceNotFound) {
        mf::LogError(fLogCategory)
          << "PMT channel mapping service is required to save LVDS states.";
      }
      throw;
    }
    fChannelMapCacheGuard.setCache(*fChannelMap);
  }
  assert(!fSaveLVDSbits || fChannelMap);
  
  //
  // configuration dump
  //
  {
    mf::LogInfo log(fLogCategory);
    log << "\nConfigured " << fInputInfo.size() << " thresholds (ADC):";
    for (auto const& [ thresholdTag, inputInfo ]: fInputInfo) {
      log << "\n * " << thresholdTag << " (from '"
        << inputInfo.triggerGatesTag.encode() << "')";
    }
    log << "\nOther parameters:"
      << "\n * LVDS requirements for the trigger: " << fPattern.description()
      << "\n * trigger logic hardware tick: " << fTriggerLogicTick
      << "\n * delay of trigger logic response by FPGA: " << fFPGAoutputDelay
      << "\n * delay of input LVDS to the trigger logic: " << fTriggerInputDelay
      << "\n * offset on FPGA tick counts: " << fFPGAtickCountOffset
      << "\n * delay from trigger evaluation to timestamping: "
        << fTriggerOutputDelay
      << "\n * input beam gate: '" << fBeamGateTag.encode()
        << "', reference time: "
        << TimeScaleSelector.get(fBeamGateReference).name()
      << "\n * emit triggers"
        << (fTriggerOnTransition
        ? " at the instant requirements become satisfied"
        : " any time the requirements are met"
        )
      ;
    if (fDeadTime == std::numeric_limits<nanoseconds>::max())
      log << "\n * only one trigger per beam gate (infinite dead time)";
    else {
      log << "\n * veto time after a trigger in one gate: " << fDeadTime
        << "\n * retriggering bit:";
      if (config().RetriggeringBit() >= NTriggerBits) {
        log << " none (#" << config().RetriggeringBit()
          << ", 0x" << std::hex << fRetriggeringMask << std::dec << ")";
      }
      else {
        log << " #" << config().RetriggeringBit() << " (0x"
          << std::hex << fRetriggeringMask << std::dec << ")";
      }
    } // if no dead time ... else
    log << "\n * bits for triggering cryostat:";
    if (config().CryostatFirstBit() >= NTriggerBits) 
      log << " disabled (#" << config().CryostatFirstBit() << ")";
    else {
      geo::GeometryCore const& geom = *lar::providerFrom<geo::Geometry>();
      unsigned int const firstBit = config().CryostatFirstBit();
      unsigned int const NCryostats = geom.Ncryostats();
      log << " #" << firstBit;
      if (NCryostats > 1) log << "-" << (firstBit + NCryostats - 1);
      log << " (0x" << std::hex << fCryostatZeroMask;
      if (NCryostats > 1)
        log << "-0x" << (fCryostatZeroMask << (NCryostats-1));
      log << std::dec << ")";
    }
    if (fExtraInfo) {
      log << "\n * will produce a sbn::ExtraTriggerInfo from the first gate";
      if (fBeamGateTimestampFrom.empty())
        log << " using art event time as trigger timestamp";
      else {
        log << " using the beam gate time and UTC timestamp from '"
          << fBeamGateTimestampFrom.encode() << "'";
      }
    }
    if (fSaveLVDSbits) {
      assert(fExtraInfo);
      log << "\n   * will save frozen LVDS states from '"
        << LVDSmoduleTag.encode() << "'";
      if (fLVDSstatusDelay != 0_ns)
        log << " after a delay of " << fLVDSstatusDelay;
    }
    log << "\n * absolute reference time from: ";
    if (!fTriggerTag.empty())
      log << "trigger data product '" << fTriggerTag.encode() << "'";
    else
      log << "event timestamp";
    
  } // local block
  
  
} // icarus::trigger::TriggerSimulationOnGates::TriggerSimulationOnGates()


//------------------------------------------------------------------------------
void icarus::trigger::TriggerSimulationOnGates::beginJob() {
  
  initializePlots();
  
} // icarus::trigger::TriggerSimulationOnGates::beginJob()


//------------------------------------------------------------------------------
void icarus::trigger::TriggerSimulationOnGates::beginRun(art::Run&) {
  
  // refresh the LVDS bit map
  if (fChannelMap && fChannelMapCacheGuard.update()) {
    // old versions of the database do not have all needed information;
    // we won't provide LVDS bits for those
    fLVDSmaps.emplace(*fChannelMap); // on failure, !fLVDSmaps.has_value()
    if (!fLVDSmaps->hasMap(icarus::trigger::LVDSbitMaps::Map::PMTpairs)) {
      mf::LogWarning(fLogCategory)
        << "PMT pair mapping could not be extracted."
        << " LVDS bits will not be simulated.";
    }
  }
  
} // icarus::trigger::TriggerSimulationOnGates::beginRun()


//------------------------------------------------------------------------------
void icarus::trigger::TriggerSimulationOnGates::produce(art::Event& event)
{
  
  //
  // prepare all the gates to run the simulation on
  //
  detinfo::DetectorTimings const detTimings {
    art::ServiceHandle<detinfo::DetectorClocksService const>()->DataFor(event)
    };
  
  std::vector<sim::BeamGateInfo> const& beamGates
    = event.getProduct<std::vector<sim::BeamGateInfo>>(fBeamGateTag);

  
  { // BEGIN local block
    mf::LogDebug log(fLogCategory);
    log << "Trigger simulation for " << beamGates.size() << " gates";
    if (!beamGates.empty()) {
      log << " ('" << fBeamGateTag.encode() << "') in "
        << TimeScaleSelector.get(fBeamGateReference).name() << " time scale:";
      for (auto const& [iGate, gate]: util::enumerate(beamGates)) {
        log << "\n [" << iGate << "]  from " << gate.Start() << " to "
          << (gate.Start() + gate.Width()) << " ns (" << gate.Width() << "ns)";
      } // for
    } // if
  } // END local block
  
  
  //
  // run the simulation on each threshold in turn
  //
  mf::LogDebug log(fLogCategory); // this will print at the end of produce()
  log << "Event " << event.id() << ":";
  
  // FIXME these two operations should be atomic
  unsigned int const firstTriggerNumber
    = fTotalGates.fetch_add(beamGates.size());
  
  for (auto const& [ iThr, thrTag ]
    : util::enumerate(util::get_elements<0U>(fInputInfo))
  ) {
    
    std::vector<std::vector<WindowTriggerInfo_t>> const triggers
      = produceForThreshold
        (event, detTimings, beamGates, iThr, thrTag, firstTriggerNumber)
      ;
    
    log << "\n * threshold " << thrTag << ": ";
    icarus::ns::util::PassCounter gateResults;
    for (std::vector<WindowTriggerInfo_t> const& triggerInfo: triggers) {
      gateResults.add(std::any_of(triggerInfo.cbegin(), triggerInfo.cend(),
        std::mem_fn(&WindowTriggerInfo_t::info)));
    }
    log << gateResults.passed() << "/" << gateResults.total()
      << " gates triggered"; // ... at least once
    
  } // for
  
  //
  // event-level plots
  //
  plotEvent(event, detTimings, beamGates);
  
} // icarus::trigger::TriggerSimulationOnGates::produce()


//------------------------------------------------------------------------------
void icarus::trigger::TriggerSimulationOnGates::endJob() {
  
  finalizePlots();
  
  printSummary();
  
} // icarus::trigger::TriggerSimulationOnGates::endJob()


//------------------------------------------------------------------------------
void icarus::trigger::TriggerSimulationOnGates::initializePlots() {
  
#if 0
  //
  // overview plots with different settings
  //
  
  std::vector<std::string> thresholdLabels;
  thresholdLabels.reserve(size(fInputInfo));
  for (std::string thr: util::get_elements<0U>(fInputInfo))
    thresholdLabels.push_back(std::move(thr));
  
  auto const beamGate = makeMyBeamGate();
  mf::LogInfo(fLogCategory)
    << "Beam gate for plots: " << beamGate.asSimulationTime()
    << " (simulation time), " << beamGate.tickRange()
    << " (optical ticks)"
    ;

  //
  // Triggering efficiency vs. ADC threshold.
  //
  auto* NTriggers = fPlots.make<TH1F>(
    "NTriggers",
    "Number of triggering events"
      ";PMT discrimination threshold  [ ADC counts ]"
      ";events",
    thresholdLabels.size(), 0.0, double(thresholdLabels.size())
    );
  util::ROOT::applyAxisLabels(NTriggers->GetXaxis(), thresholdLabels);
  
  auto* Eff = fPlots.make<TEfficiency>(
    "Eff",
    "Triggering pass fraction"
      ";PMT discrimination threshold  [ ADC counts ]"
      ";trigger pass fraction",
    thresholdLabels.size(), 0.0, double(thresholdLabels.size())
    );
  // people are said to have earned hell for things like this;
  // but TEfficiency really does not expose the interface to assign labels to
  // its axes, which supposedly could be done had we chosen to create it by
  // histograms instead of directly as recommended.
  util::ROOT::applyAxisLabels
    (const_cast<TH1*>(Eff->GetTotalHistogram())->GetXaxis(), thresholdLabels);
  
  detinfo::timescales::optical_time_ticks const triggerResolutionTicks{
    icarus::ns::util::makeDetTimings().toOpticalTicks(fTriggerLogicTick)
    };
  
  auto const& beamGateTicks = beamGate.tickRange();
  auto* TrigTime = fPlots.make<TH2F>(
    "TriggerTick",
    "Trigger time tick"
      ";optical time tick [ /" + util::to_string(triggerResolutionTicks) + " ]"
      ";PMT discrimination threshold  [ ADC counts ]"
      ";events",
    static_cast<int>(std::ceil(beamGate.lengthTicks()/triggerResolutionTicks)),
    beamGateTicks.start().value(),
    icarus::ns::util::roundup
     (beamGateTicks.start() + beamGate.lengthTicks(), triggerResolutionTicks)
     .value(),
    thresholdLabels.size(), 0.0, double(thresholdLabels.size())
    );
  util::ROOT::applyAxisLabels(TrigTime->GetYaxis(), thresholdLabels);
  
  
  // we allow some fixed margin in the plot, just in case:
  constexpr microseconds beamPlotPadding { 4_us };
  
  using detinfo::timescales::trigger_time;
  
  // hardware trigger may happen at any place within the beam gate,
  // and in this plot range I want to include the full beam gate;
  // so I take a beam gate worth of time before the trigger time,
  // and as much after it; since this plot is relative to the hardware trigger,
  // the hardware trigger time itself is 0
  icarus::ns::util::BinningSpecs const HWtrigBinning = alignBinningTo(
    icarus::ns::util::BinningSpecs{
      (- beamGate.length() - beamPlotPadding).value(),
      (beamGate.length() + beamPlotPadding).value(),
      fTriggerLogicTick.convertInto<trigger_time::interval_t>().value()
      },
      0.0
    );
  fPlots.make<TH2F>(
    "TriggerTimeVsHWTrig",
    "Time of the trigger"
      ";trigger time (relative to hardware trigger)  [ #mus ]"
      ";PMT discrimination threshold  [ ADC counts ]"
      ";triggers",
    HWtrigBinning.nBins(), HWtrigBinning.lower(), HWtrigBinning.upper(),
    thresholdLabels.size(), 0.0, double(thresholdLabels.size())
    );

  icarus::ns::util::BinningSpecs const beamGateBinning = alignBinningTo(
    icarus::ns::util::BinningSpecs{
      (-beamPlotPadding).value(),
      (beamGate.length() + beamPlotPadding).value(),
      fTriggerLogicTick.convertInto<trigger_time::interval_t>().value()
      },
      0.0
    );
  fPlots.make<TH2F>(
    "TriggerTimeVsBeamGate",
    "Time of the trigger"
      ";trigger time (relative to beam gate opening)  [ #mus ]"
      ";PMT discrimination threshold  [ ADC counts ]"
      ";triggers",
    beamGateBinning.nBins(), beamGateBinning.lower(), beamGateBinning.upper(),
    thresholdLabels.size(), 0.0, double(thresholdLabels.size())
    );

  // 
  // per-threshold plots; should this initialization be set into its own method?
  // 
  for (auto const& [ thr, info ]
    : util::zip(util::get_elements<0U>(fInputInfo), fThresholdPlots))
  {
    PlotSandbox_t& plots
      = fPlots.addSubSandbox("Thr" + thr, "Threshold: " + thr);
    
    plots.make<TGraph>(
      "TriggerTimeVsHWTrigVsBeam",
      "Time of the trigger: emulated vs. hardware"
        ";hardware trigger time (relative to beam gate opening)  [ #mus ]"
        ";emulated trigger time (relative to beam gate opening)  [ #mus ]"
      );
    
  } // for thresholds
  
  fThresholdPlots.resize(
    size(fInputInfo),
    {
      BinnedContent_t{ fEventTimeBinning },         // eventTimes
      BinnedContent_t{ HWtrigBinning.binWidth() },  // HWtrigTimeVsBeam
      BinnedContent_t{ HWtrigBinning.binWidth() },  // triggerTimesVsHWtrig
      BinnedContent_t{ beamGateBinning.binWidth() } // triggerTimesVsBeam
    }
    );
  
#endif // 0
  
} // icarus::trigger::TriggerSimulationOnGates::initializePlots()


//------------------------------------------------------------------------------
void icarus::trigger::TriggerSimulationOnGates::finalizePlots() {
  
#if 0
  
  for (auto const& [ thr, info ]
    : util::zip(util::get_elements<0U>(fInputInfo), fThresholdPlots))
  {
    PlotSandbox_t& plots = fPlots.demandSandbox("Thr" + thr);
    makeThresholdPlots(thr, plots, info);
    if (plots.empty()) fPlots.deleteSubSandbox(plots.name());
  } // for thresholds
  
  makeEventPlots();
  
#endif // 0

} // icarus::trigger::TriggerSimulationOnGates::finalizePlots()


//------------------------------------------------------------------------------
void icarus::trigger::TriggerSimulationOnGates::makeThresholdPlots(
  std::string const& threshold,
  PlotSandbox_t& plots,
  ThresholdPlotInfo_t const& plotInfo
) {
  
#if 0
  
  BinnedContent_t const* content;
  
  content = &(plotInfo.eventTimes);
  makeHistogramFromBinnedContent(plots,
    "TriggerTime",
    "Time of the triggered events"
      ";time"
      ";triggered events  [ / " + std::to_string(content->binWidth())
        + "\" ]",
    *content
    );
  
  content = &(plotInfo.HWtrigTimeVsBeam);
  makeHistogramFromBinnedContent(plots,
    "HWTrigVsBeam",
    "Time of the hardware trigger"
      ";trigger time (relative to beam gate)  [ #mus ]"
      ";events  [ / " + std::to_string(content->binWidth())
        + " #mus ]",
    *content
    );
  
  content = &(plotInfo.triggerTimesVsHWtrig);
  makeHistogramFromBinnedContent(plots,
    "TriggerTimeVsHWTrig",
    "Time of the trigger"
      ";trigger time (relative to hardware trigger)  [ #mus ]"
      ";triggers  [ / " + std::to_string(content->binWidth())
        + " #mus ]",
    *content
    );
  
  content = &(plotInfo.triggerTimesVsBeam);
  makeHistogramFromBinnedContent(plots,
    "TriggerTimeVsBeamGate",
    "Time of the trigger"
      ";trigger time (relative to beam gate opening)  [ #mus ]"
      ";triggers  [ / " + std::to_string(content->binWidth())
        + " #mus ]",
    *content
    );
  
#endif // 0
  
} // icarus::trigger::TriggerSimulationOnGates::makeThresholdPlots()



//------------------------------------------------------------------------------
void icarus::trigger::TriggerSimulationOnGates::makeEventPlots() {
  
#if 0
  
  BinnedContent_t const* content;
  
  content = &(fEventPlotInfo.eventTimes);
  makeHistogramFromBinnedContent(fPlots,
    "EventTime",
    "Time of the events"
      ";time"
      ";events  [ / " + std::to_string(content->binWidth())
        + "\" ]",
    *content
    );
  
  content = &(fEventPlotInfo.HWtrigTimeVsBeam);
  makeHistogramFromBinnedContent(fPlots,
    "HWTrigVsBeam",
    "Time of the hardware trigger"
      ";trigger time (relative to beam gate)  [ #mus ]"
      ";events  [ / " + std::to_string(content->binWidth())
        + " #mus ]",
    *content
    );
  
#endif // 0
  
} // icarus::trigger::TriggerSimulationOnGates::makeEventPlots()


//------------------------------------------------------------------------------
auto icarus::trigger::TriggerSimulationOnGates::produceForThreshold(
  art::Event& event,
  detinfo::DetectorTimings const& detTimings,
  std::vector<sim::BeamGateInfo> const& beamGates,
  std::size_t const iThr, std::string const& thrTag,
  unsigned int firstTriggerNumber
) -> std::vector<std::vector<WindowTriggerInfo_t>> {
  
//   auto& plotInfo = fThresholdPlots[iThr];
  
  //
  // get the input
  //
  art::InputTag const& dataTag = fInputInfo.at(thrTag).triggerGatesTag;
  auto const& gates = icarus::trigger::ReadTriggerGates(event, dataTag);
  
  // attempt to read LVDSgatesTag only if needed
  auto const* PMTpairGates = fSaveLVDSbits
    ? &(event.getProduct<std::vector<OpticalTriggerGateData_t>>
      (fInputInfo.at(thrTag).LVDSgatesTag))
    : nullptr
    ;
  
  // extract or verify the topology of the trigger windows
  if (fWindowMapMan(gates))
    fPatternAlg.emplace(*fWindowMapMan, fPattern, fLogCategory);
  assert(fPatternAlg);
  
  //
  // simulate the trigger response on all beam gates
  //
  std::vector<std::vector<WindowTriggerInfo_t>> allTriggerInfo; // one per gate
  auto triggers = std::make_unique<std::vector<raw::Trigger>>();
  std::unique_ptr<sbn::ExtraTriggerInfo> firstExtraInfo;
  unsigned int triggerNumber = firstTriggerNumber;
  
  EventAux_t const eventInfo = extractEventInfo(event, detTimings);
  
  for (sim::BeamGateInfo const& beamGate: beamGates) {
    
    std::vector<WindowTriggerInfo_t> triggerInfos
      = findTriggers(beamGate, gates, detTimings);
    
    if (!triggerInfos.empty()) ++fTriggerCount[iThr]; // keep the unique count
    
    //
    // fill the plots
    //
    plotTriggerResponse(iThr, thrTag, triggerInfos, detTimings);

    //
    // create and store the data product
    //

    // relative to the beam gate time (also simulation time for plain MC):
    sim::BeamGateInfo const beamGateInBGTime{
      toBeamGateTime(util::quantities::nanosecond{ beamGate.Start() }, detTimings)
        .value(),
      beamGate.Width(), beamGate.BeamType()
      };

    auto [ gateTriggers, extraInfo ] = triggerInfoToTriggerData(
      detTimings, beamGateInBGTime, eventInfo, triggerNumber++,
      triggerInfos, PMTpairGates
      );
    
    append(*triggers, std::move(gateTriggers));
    
    if (!firstExtraInfo && fExtraInfo) {
      firstExtraInfo
        = std::make_unique<sbn::ExtraTriggerInfo>(std::move(extraInfo));
    }
    
    allTriggerInfo.push_back(std::move(triggerInfos));
    
  } // for beam gates

  if (!firstExtraInfo && fExtraInfo) {
    // even with no gates at all our contract prescribes we emit extra info
    firstExtraInfo = std::make_unique<sbn::ExtraTriggerInfo>();
  }
  
  event.put(std::move(triggers), fOutputInstances[iThr]);
  if (fExtraInfo) event.put(std::move(firstExtraInfo), fOutputInstances[iThr]);
  
  return allTriggerInfo;
  
} // icarus::trigger::TriggerSimulationOnGates::produceForThreshold()


//------------------------------------------------------------------------------
void icarus::trigger::TriggerSimulationOnGates::plotEvent(
  art::Event const& event, detinfo::DetectorTimings const& detTimings,
  std::vector<sim::BeamGateInfo> const& gates
) {
  
#if 0
  
  detinfo::timescales::trigger_time const beamGateTime
    { detTimings.toTriggerTime(detTimings.BeamGateTime()) };
  
  fEventPlotInfo.eventTimes.add(eventTimestampInSeconds(event));
  fEventPlotInfo.HWtrigTimeVsBeam.add(-beamGateTime.value());
  
  // `gates` is currently unused; it may be used e.g. to show how many gates
  // were tested in each event
  
#endif // 0
  
} // icarus::trigger::TriggerSimulationOnGates::plotEvent()


//------------------------------------------------------------------------------
void icarus::trigger::TriggerSimulationOnGates::plotTriggerResponse(
  std::size_t iThr, std::string const& thrTag,
  std::vector<WindowTriggerInfo_t> const& triggerInfos,
  detinfo::DetectorTimings const& detTimings
) {
  
#if 0
  
  bool const fired = triggerInfo.info.fired();
  
  fPlots.demand<TEfficiency>("Eff").Fill(fired, iThr);
  
  if (fired) {
    using namespace detinfo::timescales;
    
    // time of the beam gate in hardware trigger time scale
    trigger_time const beamGateTime
      { detTimings.toTriggerTime(detTimings.BeamGateTime()) };
    
    optical_tick const thisTriggerTick { triggerInfo.info.atTick() };
    trigger_time const thisTriggerTimeVsHWtrig
      { detTimings.toTriggerTime(thisTriggerTick) };
    time_interval const thisTriggerTimeVsBeamGate
      { thisTriggerTimeVsHWtrig - beamGateTime };
    
    mf::LogTrace(fLogCategory)
      << "Trigger " << fPattern.tag() << " at tick " << thisTriggerTick
      << " (" << thisTriggerTimeVsHWtrig << " vs. HW trigger, "
      << thisTriggerTimeVsBeamGate << " vs. beam gate)"
      ;
    
    fPlots.demand<TH1>("NTriggers").Fill(iThr);
    fPlots.demand<TH2>("TriggerTick").Fill(thisTriggerTick.value(), iThr);
    fPlots.demand<TH2>("TriggerTimeVsHWTrig").Fill
      (thisTriggerTimeVsHWtrig.value(), iThr);
    fPlots.demand<TH2>("TriggerTimeVsBeamGate").Fill
      (thisTriggerTimeVsBeamGate.value(), iThr);
    
    PlotSandbox_t& plots{ fPlots.demandSandbox("Thr" + thrTag) };
//     plots.demand<TGraph>("TriggerTimeVsHWTrigVsBeam").AddPoint( // ROOT 6.24?
    TGraph& graph = plots.demand<TGraph>("TriggerTimeVsHWTrigVsBeam");
    graph.SetPoint(graph.GetN(),
      -beamGateTime.value(), thisTriggerTimeVsBeamGate.value()
      );
    
    ThresholdPlotInfo_t& plotInfo { fThresholdPlots[iThr] };
    plotInfo.HWtrigTimeVsBeam.add(-beamGateTime.value());
    plotInfo.triggerTimesVsHWtrig.add(thisTriggerTimeVsHWtrig.value());
    plotInfo.triggerTimesVsBeam.add(thisTriggerTimeVsBeamGate.value());
    
  }
  
#endif // 0
  
} // icarus::trigger::TriggerSimulationOnGates::plotTriggerResponse()


//------------------------------------------------------------------------------
void icarus::trigger::TriggerSimulationOnGates::printSummary() const {
  
  //
  // summary from our internal counters
  //
  mf::LogInfo log(fLogCategory);
  log
    << "Summary of triggers for " << fTriggerCount.size()
    << " thresholds (ADC) with pattern: " << fPattern.description()
    ;
  for (auto const& [ count, thr ]
    : util::zip(fTriggerCount, util::get_elements<0U>(fInputInfo)))
  {
    log << "\n  threshold " << thr
      << ": " << count;
    if (fTotalGates > 0U) {
      log << "/" << fTotalGates
        << " (" << (double(count) / fTotalGates * 100.0) << "%)";
    }
    else log << " gates triggered";
  } // for
  
} // icarus::trigger::TriggerSimulationOnGates::printSummary()


//------------------------------------------------------------------------------
template <typename Time>
auto icarus::trigger::TriggerSimulationOnGates::toElectronicsTime
  (Time time, detinfo::DetectorTimings const& detTimings) const
  -> electronics_time
{
  if constexpr(util::quantities::concepts::is_point_v<Time>) {
    return detTimings.toElectronicsTime(time);
  }
  else { // plain time point, to be interpreted according to the configuration
    switch (fBeamGateReference) {
      case util::TimeScale::Electronics:
        return electronics_time{ time };
      case util::TimeScale::BeamGate:
        return detTimings.BeamGateTime() + nanoseconds{ time };
      case util::TimeScale::Trigger:
        return toElectronicsTime
          (detinfo::timescales::trigger_time{ time }, detTimings);
        break;
      case util::TimeScale::Simulation:
        return toElectronicsTime
          (detinfo::timescales::simulation_time{ time }, detTimings);
      default:
        throw art::Exception{ art::errors::Configuration }
          << "Conversion of times from reference '"
          << TimeScaleSelector.get(fBeamGateReference).name()
          << "' not supported.\n";
    } // switch
  } // if ... else
  
} // icarus::trigger::TriggerSimulationOnGates::toElectronicsTime()


//------------------------------------------------------------------------------
template <typename Time>
auto icarus::trigger::TriggerSimulationOnGates::toBeamGateTime
  (Time time, detinfo::DetectorTimings const& detTimings) const -> nanoseconds
{
  // currently (LArSoft v11_00_00) `detinfo::DetectorTimings` does not support
  // beam gate timescale conversion, so we need to do it "by hand" from...
  // electronics time, as usual
  return toElectronicsTime(time, detTimings) - detTimings.BeamGateTime();
} // icarus::trigger::TriggerSimulationOnGates::toBeamGateTime()


//------------------------------------------------------------------------------
auto icarus::trigger::TriggerSimulationOnGates::extractEventInfo
  (art::Event const& event, detinfo::DetectorTimings const& detTimings) const
  -> EventAux_t
{
  /*
   * 1. Default: timestamp from event time, beam gate time from DetectorClocks.
   * 2. If BeamGateTimestampFrom is valid and available, override timestamp with
   *    its value.
   * 3. If a trigger is also available, override the beam gate time with the value
   *    from there.
   */
  mf::LogTrace log(fLogCategory);
  log
    <<   "Event number:      " << event.event()
    << "\nEvent time:        " << TimestampToUTC(event.time())
    << "\nFrom service:"
    << "\n  beam gate time:  " << detTimings.BeamGateTime()
    << "\n  trigger time:    " << detTimings.TriggerTime()
      << " (+" << (detTimings.TriggerTime() - detTimings.BeamGateTime()) << ")"
    ;
  
  // 1. defaults
  EventAux_t eventInfo{
      TimestampToUTC(event.time()) // reference time (absolute)
    , event.event()                // event
    , detTimings.BeamGateTime()    // reference time (relative)
    , detTimings.TriggerTime()     // hardware trigger time (relative)
    , detTimings.BeamGateTime()    // hardware beam gate time (relative)
    };
  
  do { // dummy loop for fast break out
    
    // 2. override beam gate timestamp
    if (fBeamGateTimestampFrom.empty()) break;
    
    auto const& extraInfo
      = event.getProduct<sbn::ExtraTriggerInfo>(fBeamGateTimestampFrom);
    
    if (!sbn::ExtraTriggerInfo::isValidTimestamp(extraInfo.triggerTimestamp))
      break;
    
    eventInfo.absTime = extraInfo.triggerTimestamp;
    log << std::fixed << std::setprecision(3) // "permanent"
      << "\nFrom trigger data product ('" << fBeamGateTimestampFrom.encode()
        << "')"
      << "\n  event time:      " << timestampToStr(eventInfo.absTime)
        << " [used]"
      ;
    
    // 3. override beam gate time
    
    // trigger data product may be empty, but it must be present
    auto const& triggers
      = event.getProduct<std::vector<raw::Trigger>>(fBeamGateTimestampFrom);
    raw::Trigger const* trig = triggers.empty()? nullptr: &(triggers[0]);
    
    if (trig) {
      eventInfo.triggerTime = electronics_time{ trig->TriggerTime() };
      eventInfo.beamGateTime = electronics_time{ trig->BeamGateTime() };
      eventInfo.relTime = eventInfo.beamGateTime;
      log
        << "\n  beam gate time:  " << eventInfo.beamGateTime << " [used]"
        << "\n  trigger time:    " << eventInfo.triggerTime
          << " (+" << (eventInfo.triggerTime - eventInfo.beamGateTime) << ")"
        ;
    }
    else {
      log
        << "\n  trigger time:    n/a"
        << "\n  beam gate time:  n/a"
        ;
    }
    
  } while (false);
  log
    << "\nReference time:"
    << "\n  absolute:        " << timestampToStr(eventInfo.absTime) << " (UTC)"
    << "\n  relative:        " << eventInfo.relTime << " (electronics scale)"
    ;
  
  return eventInfo;
  
} // icarus::trigger::TriggerSimulationOnGates::extractEventInfo()


//------------------------------------------------------------------------------
std::uint64_t icarus::trigger::TriggerSimulationOnGates::TimestampToUTC
  (art::Timestamp const& ts)
{
  // for some inexplicable reason, some timestamps are saved with whole seconds
  // in timeHigh() and nanoseconds in timeLow() (data?), others with the most
  // significant bits in timeHigh() and the least significant bits in timeLow();
  // this heuristic detects which is the case and unpacks it accordingly
  // (safe since our data is all well past September 2001, UTC 10^9).
  return (ts.timeHigh() < 1'000'000'000UL)
    ? static_cast<std::uint64_t>(ts.value())
    : static_cast<std::uint64_t>(ts.timeHigh()) * 1'000'000'000ULL
      + static_cast<std::uint64_t>(ts.timeLow());
} // icarus::trigger::TriggerSimulationOnGates::TimestampToUTC()


//------------------------------------------------------------------------------
auto icarus::trigger::TriggerSimulationOnGates::findTriggers(
  sim::BeamGateInfo const& beamGate,
  icarus::trigger::SlidingWindowPatternAlg::TriggerGates_t const& gates,
  detinfo::DetectorTimings const& detTimings
) const -> std::vector<WindowTriggerInfo_t> {

  auto const nextTrigger
    = [this, &gates, &detTimings](optical_tick start, optical_tick stop)
    { return findFirstTrigger(start, stop, gates, detTimings); };
    
  std::vector<WindowTriggerInfo_t> triggerInfos;
    
  // relative to the beam gate time;
  // because the LVDS input arrives late, when we open the gate we still see
  // older input; so we point our algorithm toward the past;
  // it is effectively the coincidence with the beam gate which determines which
  // activity is evaluated for the trigger: the coincidence with the first tick
  // at beam gate opening operates on data that is delayed by the trigger input
  // and the FPGA output delays (by definition of these two delays).
  electronics_time const beamGateTime = toElectronicsTime
    (util::quantities::nanosecond{ beamGate.Start() }, detTimings);
  electronics_time const startTime
    = beamGateTime - fTriggerInputDelay - fFPGAoutputDelay;
  electronics_time const stopTime
    = startTime + util::quantities::nanosecond{ beamGate.Width() };
  
  // the alignment of the FPGA clock is questionable; but one could argue that
  // it is strongly correlated with the actual (hardware) trigger time;
  // since we have it (and it's likely 1500 us), we can use it here
  DiscreteTime<FPGAtick_t> const FPGAclock
    { detTimings, fTriggerLogicTick, detTimings.TriggerTime() };
  
  FPGAtick_t nextFPGAtick = FPGAclock.toTick(startTime);
  FPGAtick_t const stopFPGAtick = FPGAclock.toTick(stopTime);
  auto const FPGAtoOpticalTick = [&detTimings,&FPGAclock](FPGAtick_t tick)
    { return detTimings.toOpticalTick(FPGAclock.toTime(tick)); };
  auto const opticalToFPGAtick = [&detTimings,&FPGAclock](optical_tick tick)
    { return FPGAclock.toTick(tick); };
  
  optical_tick const stopTick = FPGAtoOpticalTick(stopFPGAtick);
  
  if (fTriggerOnTransition) --nextFPGAtick;
  
  mf::LogTrace(fLogCategory)
    << "Looking for a trigger between FPGA ticks "
    << nextFPGAtick << " and " << stopFPGAtick
    << " ([ " << FPGAclock.toTime(nextFPGAtick) << " ; "
    << FPGAclock.toTime(stopFPGAtick)
    << " [, gate start " << beamGateTime
    << " [electronics time] and including a " << fTriggerInputDelay
    << " delay on trigger input plus a " << fFPGAoutputDelay
    << " delay on FPGA output"
    << (fTriggerOnTransition? " and 1 trailing tick to evaluate transition": "")
    << ")";
  
  while (nextFPGAtick < stopFPGAtick) {
    
    optical_tick startTick = FPGAtoOpticalTick(nextFPGAtick);
    WindowTriggerInfo_t triggerInfo = nextTrigger(startTick, stopTick);
    if (!triggerInfo) break;
    
    // because of clocks misalignment and of the flooring of tick numbers,
    // the optical tick of the trigger (triggerFPGAtick) may correspond to a
    // time earlier than the time of the first FPGA tick (nextFPGAtick)
    FPGAtick_t triggerFPGAtick
      = std::max(FPGAclock.toTick(triggerInfo.info.atTick()), nextFPGAtick);
    
    // if detecting transitions, `start` will be kept at the closing of the
    // current trigger; otherwise, after a dead time from the previous trigger
    if (fTriggerOnTransition && (triggerFPGAtick == nextFPGAtick)) {
      // trigger at the very gate start means no transition occurred,
      // need to look for another one
      // shouldn't happen after the first trigger:
      assert(triggerInfos.empty());
      
      // corner case: if the trigger was only 1 FPGA tick wide *and* it was
      // marked before the opening of the gate (per clock misalignment above),
      // the end FPGA tick of the trigger is the same as the start tick;
      // we do want to skip the latter, so we increase it
      nextFPGAtick = std::max
        (opticalToFPGAtick(triggerInfo.info.endTick()), triggerFPGAtick) + 1;
      // also, make sure we don't end up on the optical tick we just skipped
      startTick = std::max
        (FPGAtoOpticalTick(nextFPGAtick), incrementTick(startTick));
      mf::LogTrace(fLogCategory)
        << "Suppressed a trigger at gate start (optical tick #"
        << triggerInfo.info.atTick() << " -- " << triggerInfo.info.endTick()
        << ", FPGA tick " << triggerFPGAtick
        << ") from window #" << triggerInfo.extra.windowIndex
        << "; restarting from tick " << startTick
        << " (FPGA tick " << nextFPGAtick << ", "
        << FPGAclock.toTime(nextFPGAtick) << ")";
      
      triggerInfo = nextTrigger(startTick, stopTick);
      if (!triggerInfo) {
        mf::LogTrace(fLogCategory)
          << "No triggers found after the suppressed one.";
        break;
      }
      
      triggerFPGAtick
        = std::max(FPGAclock.toTick(triggerInfo.info.atTick()), nextFPGAtick);
      
    } // if suppressing first trigger
    
    // FIXME what do we do with statistics and plots?
//     plotInfo.eventTimes.add(eventTimestampInSeconds(event));
    
    FPGAtick_t const endTriggerFPGAtick
      = FPGAclock.toTick(triggerInfo.info.endTick());
    
    mf::LogTrace(fLogCategory)
      << "Found a trigger at optical tick #" << triggerInfo.info.atTick()
      << " (FPGA tick " << triggerFPGAtick << ", "
      << FPGAclock.toTime(triggerFPGAtick)
      << ", off at tick " << endTriggerFPGAtick
      << ") from window #" << triggerInfo.extra.windowIndex;
    
    // trigger may fall in the optical tick range but outside the FPGA tick one
    // because of clock misalignment
    if (triggerFPGAtick >= stopFPGAtick) {
      mf::LogTrace(fLogCategory)
        << " => discarded: fell outside FPGA tick range: >= " << stopFPGAtick;
      break;
    }
    
    // restart after some dead time (if may be infinite, so needs cap);
    // if triggering on transitions, skip at least to the end of this trigger
    nextFPGAtick = cappedSum(nextFPGAtick, fFPGAticksSkippedAfterTrigger);
    if (fTriggerOnTransition)
      nextFPGAtick = std::max(nextFPGAtick, endTriggerFPGAtick);
    if (nextFPGAtick < std::numeric_limits<FPGAtick_t>::max()) {
      mf::LogTrace(fLogCategory)
        << " => restarting from FPGA tick " << nextFPGAtick
        << " (tick #" << FPGAtoOpticalTick(nextFPGAtick) << ", "
        << FPGAclock.toTime(nextFPGAtick);
    }

    triggerInfos.push_back(std::move(triggerInfo));
    
  } // while
  
  return triggerInfos;
} // icarus::trigger::TriggerSimulationOnGates::findTriggers()


//------------------------------------------------------------------------------
auto icarus::trigger::TriggerSimulationOnGates::findFirstTrigger(
    optical_tick start, optical_tick stop,
  icarus::trigger::SlidingWindowPatternAlg::TriggerGates_t const& gates,
  detinfo::DetectorTimings const& detTimings
) const -> WindowTriggerInfo_t {
  
  detinfo::DetectorClocksData const& detClocks = detTimings.clockData();
  
  icarus::trigger::ApplyBeamGateClass const applyBeamGate
   = makeApplyBeamGate(start, stop - start, detClocks, fLogCategory);
  
  mf::LogTrace(fLogCategory) << "Applying gate: " << applyBeamGate;
  
  return fPatternAlg->simulateResponse(applyBeamGate.applyToAll(gates));
  
} // icarus::trigger::TriggerSimulationOnGates::findFirstTrigger()


//------------------------------------------------------------------------------
std::pair<std::vector<raw::Trigger>, sbn::ExtraTriggerInfo>
icarus::trigger::TriggerSimulationOnGates::triggerInfoToTriggerData(
  detinfo::DetectorTimings const& detTimings,
  sim::BeamGateInfo const& beamGate,
  EventAux_t const& eventInfo,
  unsigned int triggerNumber, std::vector<WindowTriggerInfo_t> const& info,
  std::vector<OpticalTriggerGateData_t> const* PMTpairGates
) const {
  
  // scale is always the current electronics time (from DetectorClocks)
  electronics_time const gateTime
    = detTimings.BeamGateTime() + nanoseconds{ beamGate.Start() };
  TriggerBits_t const beamBits = fBeamBits.value_or(makeTriggerBits(beamGate));

  std::vector<raw::Trigger> triggers;
  
  sbn::ExtraTriggerInfo extraInfo;
  assert(!sbn::ExtraTriggerInfo::isValidID(extraInfo.triggerID));
  // these are fixed by the gate and set this way whether trigger fired or not:
  extraInfo.triggerType = sbn::bits::triggerType::Majority;
  extraInfo.sourceType  = beamTypeToTriggerSource(beamGate.BeamType());
  extraInfo.gateID      = eventInfo.event;
  extraInfo.gateCount   = eventInfo.event;
  extraInfo.beamGateTimestamp = electronicsTimeToTimestamp(gateTime, eventInfo);
  
  TriggerBits_t retriggerMask { 0 };
  bool fillExtraInfo = fExtraInfo;
  for (WindowTriggerInfo_t const& trInfo: info) {
    
    if (trInfo.info.fired()) { // trigger fired
      // trigger time points to the PMT waveform optical tick when trigger
      // requirements were met: to compare with the beam gate (and require
      // coincidence, in principle: `triggerBeamCoincidence`), the input delay
      // and the FPGA output delay must be added (and because of these delays
      // the trigger tick may be earlier than the beam gate opening time);
      // to obtain a timestamp, the trigger output delay must be added too.
      electronics_time const triggerTime
        = detTimings.toElectronicsTime(trInfo.info.atTick());
      electronics_time const triggerLogicStart
        = triggerTime + fTriggerInputDelay;
      electronics_time const triggerBeamCoincidence
        = triggerLogicStart + fFPGAoutputDelay;
      electronics_time const timestampedTriggerTime
        = triggerBeamCoincidence + fTriggerOutputDelay;
      mf::LogTrace(fLogCategory) << "Requirements met at " << triggerTime
        << ", logic evaluation started at " << triggerLogicStart
        << ", result compared to beam gate at " << triggerBeamCoincidence
        << " and timestamped at " << timestampedTriggerTime;
      
      // find the location and set the bits accordingly
      geo::CryostatID const triggeringCryo
        = WindowCryostat(fWindowMapMan->info(trInfo.extra.windowIndex));
      TriggerBits_t const sourceMask = triggeringCryo.isValid
        ? (fCryostatZeroMask << triggeringCryo.Cryostat): 0U;
      
      triggers.emplace_back(
        triggerNumber,                         // counter
        double(timestampedTriggerTime),        // trigger time
        double(gateTime),                      // beam gate
        beamBits | retriggerMask | sourceMask  // bits
        );
      
      retriggerMask = fRetriggeringMask;
      
      if (fillExtraInfo) {
        
        sbn::bits::triggerLocationMask const triggerLocationBits
          = cryoIDtoTriggerLocation(triggeringCryo);
        
        // if this is first trigger in the beam gate, fill ExtraTriggerInfo anew
        if (extraInfo.triggerID == sbn::ExtraTriggerInfo::NoID) {
          
          auto const setCryoTrigger
            = [&extraInfo](std::size_t side, nanoseconds beamToTrigger)
            {
              sbn::ExtraTriggerInfo::CryostatInfo& cryoInfo
                = extraInfo.cryostats[side];
              cryoInfo.triggerLogicBits
                = mask(sbn::bits::triggerLogic::PMTPairMajority);
              cryoInfo.beamToTrigger
                = static_cast<unsigned int>(beamToTrigger.value());
            };
          
          extraInfo.triggerTimestamp
            = electronicsTimeToTimestamp(timestampedTriggerTime, eventInfo);
          
          extraInfo.triggerID    = triggerNumber;
          extraInfo.triggerCount = triggerNumber;
          
          extraInfo.triggerLocationBits = triggerLocationBits;
          
          // include the input delay only
          nanoseconds const beamToTrigger
            = triggerLogicStart - gateTime + fFPGAtickCountOffset;
          
          if (triggerLocationBits & mask(sbn::bits::triggerLocation::CryoEast))
            setCryoTrigger(sbn::ExtraTriggerInfo::EastCryostat, beamToTrigger);
          if (triggerLocationBits & mask(sbn::bits::triggerLocation::CryoWest))
            setCryoTrigger(sbn::ExtraTriggerInfo::WestCryostat, beamToTrigger);
          
          if (fSaveLVDSbits) {
            assert(PMTpairGates);
            optical_tick const LVDSfreezeTick
              = detTimings.toOpticalTick(triggerLogicStart + fLVDSstatusDelay);
            mf::LogTrace(fLogCategory) << "Freezing LVDS states at tick "
              << LVDSfreezeTick << " (" << triggerLogicStart << " trigger + "
              << fLVDSstatusDelay << " delay = "
              << (triggerLogicStart + fLVDSstatusDelay) << ")";
            LVDSbitArrays_t const LVDSbits
              = extractLVDSstatus(LVDSfreezeTick, *PMTpairGates);
            for (std::size_t const cryo
              : util::counter(sbn::ExtraTriggerInfo::MaxCryostats)
            ) {
              
              extraInfo.cryostats[cryo].LVDSstatus = LVDSbits[cryo];
              
            } // for cryostat
          } // if saving LVDS bits
          
        } // if first trigger
        
        // update the counts
        if (triggerLocationBits & mask(sbn::bits::triggerLocation::CryoEast))
          ++(extraInfo.cryostats[sbn::ExtraTriggerInfo::EastCryostat].triggerCount);
        if (triggerLocationBits & mask(sbn::bits::triggerLocation::CryoWest))
          ++(extraInfo.cryostats[sbn::ExtraTriggerInfo::WestCryostat].triggerCount);
        
      } // fill extra info
      
    }
    else { // trigger did not fire
      
      // nothing to do for raw::Trigger: we just don't produce any
      
      if (fillExtraInfo) {
        extraInfo.triggerTimestamp  = sbn::ExtraTriggerInfo::NoTimestamp;
        extraInfo.triggerID = sbn::ExtraTriggerInfo::NoID;
      } // if extra info
    } // if fired... else
    
  } // for
  
  if (triggers.empty() && fEmitEmpty) {
    
    triggers.emplace_back(
      triggerNumber,                          // counter
      std::numeric_limits<double>::lowest(),  // trigger time
      double(gateTime),                   // beam gate in electronics time scale
      0                                       // bits
      );
    
  } // if
  
  return { std::move(triggers), std::move(extraInfo) };
  
} // icarus::trigger::TriggerSimulationOnGates::triggerInfoToTriggerData()


//------------------------------------------------------------------------------
sbn::triggerSourceMask
icarus::trigger::TriggerSimulationOnGates::makeTriggerBits
  (sim::BeamGateInfo const& beamInfo)
  { return mask(beamTypeToTriggerSource(beamInfo.BeamType())); }


//------------------------------------------------------------------------------
sbn::triggerSource
icarus::trigger::TriggerSimulationOnGates::beamTypeToTriggerSource
  (sim::BeamType_t beamType)
{
  
  switch (beamType) {
    case sim::kBNB: return sbn::bits::triggerSource::BNB;
    case sim::kNuMI: return sbn::bits::triggerSource::NuMI;
    case sim::kUnknown:
    default:
      return sbn::bits::triggerSource::Unknown;
  } // switch
  
} // icarus::trigger::TriggerSimulationOnGates::beamTypeToTriggerSource()


//------------------------------------------------------------------------------
sbn::bits::triggerLocationMask
icarus::trigger::TriggerSimulationOnGates::cryoIDtoTriggerLocation
  (geo::CryostatID const& cid)
{
  
  if      (cid == geo::CryostatID{ 0 })
    return mask(sbn::bits::triggerLocation::CryoEast);
  else if (cid == geo::CryostatID{ 1 })
    return mask(sbn::bits::triggerLocation::CryoWest);
  else
    return mask(sbn::bits::triggerLocation::NBits);
  
} // icarus::trigger::TriggerSimulationOnGates::cryoIDtoTriggerLocation()


//------------------------------------------------------------------------------
auto icarus::trigger::TriggerSimulationOnGates::extractLVDSstatus(
  optical_tick triggerTick,
  std::vector<OpticalTriggerGateData_t> const& PMTgates
) const -> LVDSbitArrays_t {
  /*
   * For each "logic" bit of each cryostat and PMT wall,
   * we ask the mapping which channels that bit is associated to,
   * and find the gate with those gates.
   * The state of that gate at `triggerTick` becomes the value of the bit.
   */
  
  LVDSbitArrays_t LVDSbits;
  for (auto& cryoBits: LVDSbits) cryoBits.fill(0);
  
  assert(fLVDSmaps);
  if (!fLVDSmaps->hasMap(icarus::trigger::LVDSbitMaps::Map::PMTpairs))
    return LVDSbits;
  
  // map channel -> gate containing it
  std::vector<OpticalTriggerGateData_t const*> const gateMap
    = makeGateMap(PMTgates);
  
  auto const mask
    = [](auto bitNo){ return 1ULL << static_cast<std::uint64_t>(bitNo); };
  
  using icarus::trigger::PMTpairBitID;
  for (std::size_t const cryostat:
    { sbn::ExtraTriggerInfo::EastCryostat, sbn::ExtraTriggerInfo::WestCryostat }
  ) {
    
    for (std::size_t const PMTwall:
      { sbn::ExtraTriggerInfo::EastPMTwall, sbn::ExtraTriggerInfo::WestPMTwall }
    ) {
      
      std::uint64_t bits = 0;
      
      for (auto const bit: util::counter<PMTpairBitID::StatusBit_t>(64)) {
        
        PMTpairBitID const bitID{ cryostat, PMTwall, bit };
        std::vector<raw::Channel_t> const& channels
          = fLVDSmaps->bitSource(bitID).channels;
        
        if (channels.empty()) continue; // bit not mapped to anything
        
        // find the relevant gate
        raw::Channel_t const matchingChannel = channels.front();
        OpticalTriggerGateData_t const* LVDSgate = gateMap.at(matchingChannel);
        
        if (!LVDSgate) {
          mf::LogWarning log{ fLogCategory };
          log << "LVDS status " << bitID << " (" << channels.size()
            << " channels: ";
          for (raw::Channel_t const channel: channels) log << " " << channel;
          log << ") is not covered by any LVDS gate.";
          continue;
        }
        
        // check the full matching
        if (!matchChannelList(*LVDSgate, channels)) {
          art::Exception e{ art::errors::Unknown };
          e << "LVDS status " << bitID << " (" << channels.size() <<
            " channels: ";
          for (raw::Channel_t const channel: channels) e << " " << channel;
          e << ") matched to a LVDS gate from a different list of channels (";
          for (raw::Channel_t const channel: LVDSgate->channels())
            e << " " << channel;
          e << "); matching channel: " << matchingChannel << ".\n";
          throw e;
        } // if not matching channels
        
        // extract the value
        bool const bitValue = LVDSgate->isOpen(triggerTick.value());
        if (bitValue) bits |= mask(bit);
        
      } // bit
      
      LVDSbits[cryostat][PMTwall] = bits;
      
    } // PMT wall
  } // cryostat
  
  return LVDSbits;
} // icarus::trigger::TriggerSimulationOnGates::extractLVDSstatus()


//------------------------------------------------------------------------------
bool icarus::trigger::TriggerSimulationOnGates::matchChannelList(
  OpticalTriggerGateData_t const& gate,
  std::vector<raw::Channel_t> const& channels
) {
  
  // brute force
  auto const channelIsInList = [&chList=channels](raw::Channel_t ch)
    { return std::find(chList.begin(), chList.end(), ch) != chList.end(); };
  for (raw::Channel_t channel: gate.channels())
    if (!channelIsInList(channel)) return false;
  return true;
  
} // icarus::trigger::TriggerSimulationOnGates::matchChannelList()


//------------------------------------------------------------------------------
auto icarus::trigger::TriggerSimulationOnGates::makeGateMap
  (std::vector<OpticalTriggerGateData_t> const& gates)
  -> std::vector<OpticalTriggerGateData_t const*>
{
  // map channel -> gate containing it
  std::vector<OpticalTriggerGateData_t const*> gateMap
    (icarus::trigger::LVDSbitMaps::NChannels, nullptr);
  for (OpticalTriggerGateData_t const& gate: gates) {
    for (raw::Channel_t const channel: gate.channels()) {
      gateMap.at(channel) = &gate;
    }
  }
  return gateMap;
} // icarus::trigger::TriggerSimulationOnGates::makeGateMap()


//------------------------------------------------------------------------------
TH1* icarus::trigger::TriggerSimulationOnGates::makeHistogramFromBinnedContent(
  PlotSandbox_t& plots,
  std::string const& name, std::string const& title,
  BinnedContent_t const& binnedContent
) const {
  
  if (binnedContent.empty()) return nullptr;
  
  TH1* hist = plots.make<TH1F>(
    name, title,
    binnedContent.nBins(), binnedContent.min(), binnedContent.max()
    );
  
  // directly transfer the content bin by bin
  unsigned int total = 0U;
  for (auto [ iBin, count ]: util::enumerate(binnedContent)) {
    hist->SetBinContent(iBin + 1, count);
    total += count;
  }
  hist->SetEntries(static_cast<double>(total));
  return hist;
} // icarus::trigger::TriggerSimulationOnGates::makeHistogramFromBinnedContent


//------------------------------------------------------------------------------
auto icarus::trigger::TriggerSimulationOnGates::skipTicksAfterTrigger() const
  -> FPGAtick_t
{
  // after each trigger, skip
  // at least one trigger resolution unit, and at least the dead time
  return (fDeadTime == std::numeric_limits<nanoseconds>::max())
    ? std::numeric_limits<FPGAtick_t>::max()
    : static_cast<FPGAtick_t>
      (std::ceil(std::max(fDeadTime, fTriggerLogicTick) / fTriggerLogicTick))
    ;
} // icarus::trigger::TriggerSimulationOnGates::skipTicksAfterTrigger()


//------------------------------------------------------------------------------
std::uint64_t
icarus::trigger::TriggerSimulationOnGates::electronicsTimeToTimestamp
  (electronics_time t, EventAux_t const& eventInfo) const
{
  return eventInfo.absTime + std::llround
    ((t - eventInfo.relTime).convertInto<nanoseconds>().value());
}


//------------------------------------------------------------------------------
double icarus::trigger::TriggerSimulationOnGates::eventTimestampInSeconds
  (art::Timestamp const& time)
{
  return static_cast<double>(TimestampToUTC(time)) / 1e9;
}


//------------------------------------------------------------------------------
double icarus::trigger::TriggerSimulationOnGates::eventTimestampInSeconds
  (art::Event const& event)
  { return eventTimestampInSeconds(event.time()); }


//------------------------------------------------------------------------------
art::InputTag icarus::trigger::TriggerSimulationOnGates::makeTag
  (art::InputTag const& defModule, std::string const& thresholdStr)
{
  if (!thresholdStr.empty() && !defModule.instance().empty()) {
    throw art::Exception(art::errors::Configuration)
      << "Module tag instance name (`TriggerGatesTag`: '"
      << defModule.encode() << "') and the threshold '" << thresholdStr
      << "' are both set. One of them must be empty.\n";
  }
  return { defModule.label(), thresholdStr, defModule.process() };
} // icarus::trigger::TriggerSimulationOnGates::makeTag()


//------------------------------------------------------------------------------
std::string icarus::trigger::TriggerSimulationOnGates::timestampToStr
  (std::uint64_t timestamp)
{
  return sbn::ExtraTriggerInfo::isValidTimestamp(timestamp)
    ? std::to_string(timestamp): "<invalid>";
}


//------------------------------------------------------------------------------
DEFINE_ART_MODULE(icarus::trigger::TriggerSimulationOnGates)


//------------------------------------------------------------------------------
