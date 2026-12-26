# MAVLink v2 & FlightGear FGNetFDM UDP Bridge (PX4 / ArduPilot SITL & 3D Visualization)
# Native Julia implementation using Julia stdlib Sockets.

const MAVLINK_V2_STX = 0xFD
const MAVLINK_V2_HEADER_LEN = 10

"""
    mavlink_crc_accumulate(byte::UInt8, crc::UInt16) -> UInt16

Accumulate one byte into an X.25 CRC-16/MCRF4XX checksum (`init = 0xFFFF`).
"""
@inline function mavlink_crc_accumulate(byte::UInt8, crc::UInt16)
    tmp = byte ⊻ UInt8(crc & 0x00FF)
    tmp = tmp ⊻ (tmp << 4)
    return (crc >> 8) ⊻ (UInt16(tmp) << 8) ⊻ (UInt16(tmp) << 3) ⊻ (UInt16(tmp) >> 4)
end

"""
    mavlink_crc16(bytes::AbstractVector{UInt8}; crc_extra::Union{Nothing,UInt8}=nothing) -> UInt16

Compute X.25 CRC-16/MCRF4XX over `bytes`, optionally appending `crc_extra`.
"""
function mavlink_crc16(bytes::AbstractVector{UInt8}; crc_extra::Union{Nothing,UInt8}=nothing)
    crc = 0xFFFF
    @inbounds for i in eachindex(bytes)
        crc = mavlink_crc_accumulate(bytes[i], crc)
    end
    if crc_extra !== nothing
        crc = mavlink_crc_accumulate(crc_extra, crc)
    end
    return crc
end

"""
    mavlink_crc_extra(msgid::Integer) -> Union{Nothing,UInt8}

Return the standard MAVLink `common.xml` `CRC_EXTRA` byte for supported message IDs.
"""
@inline function mavlink_crc_extra(msgid::Integer)
    id = UInt32(msgid)
    if id == 0x00000000
        return UInt8(50)   # HEARTBEAT
    elseif id == 0x0000001e
        return UInt8(39)   # ATTITUDE (30)
    elseif id == 0x00000020
        return UInt8(185)  # LOCAL_POSITION_NED (32)
    elseif id == 0x00000021
        return UInt8(104)  # GLOBAL_POSITION_INT (33)
    elseif id == 0x0000004a
        return UInt8(20)   # VFR_HUD (74)
    elseif id == 0x0000005d
        return UInt8(47)   # HIL_ACTUATOR_CONTROLS (93)
    elseif id == 0x0000006b
        return UInt8(108)  # HIL_SENSOR (107)
    elseif id == 0x00000071
        return UInt8(124)  # HIL_GPS (113)
    elseif id == 0x00000073
        return UInt8(4)    # HIL_STATE_QUATERNION (115)
    else
        return nothing
    end
end

# ------------------------------------------------------------------------------
# Typed MAVLink v2 Message Structs
# ------------------------------------------------------------------------------

"Abstract supertype for all typed MAVLink v2 message payloads."
abstract type AbstractMAVLinkMessage end

"""MAVLink `HEARTBEAT` (msgid = 0)."""
struct MAVLinkHeartbeat <: AbstractMAVLinkMessage
    custom_mode::UInt32
    type::UInt8
    autopilot::UInt8
    base_mode::UInt8
    system_status::UInt8
    mavlink_version::UInt8
end
function MAVLinkHeartbeat(;
    custom_mode::Integer=0,
    type::Integer=1,          # MAV_TYPE_FIXED_WING
    autopilot::Integer=12,    # MAV_AUTOPILOT_PX4
    base_mode::Integer=0,
    system_status::Integer=4, # MAV_STATE_ACTIVE
    mavlink_version::Integer=3,
)
    return MAVLinkHeartbeat(UInt32(custom_mode), UInt8(type), UInt8(autopilot),
        UInt8(base_mode), UInt8(system_status), UInt8(mavlink_version))
end

"""MAVLink `ATTITUDE` (msgid = 30)."""
struct MAVLinkAttitude <: AbstractMAVLinkMessage
    time_boot_ms::UInt32
    roll::Float32
    pitch::Float32
    yaw::Float32
    rollspeed::Float32
    pitchspeed::Float32
    yawspeed::Float32
end

"""MAVLink `LOCAL_POSITION_NED` (msgid = 32)."""
struct MAVLinkLocalPositionNED <: AbstractMAVLinkMessage
    time_boot_ms::UInt32
    x::Float32
    y::Float32
    z::Float32
    vx::Float32
    vy::Float32
    vz::Float32
end

"""MAVLink `GLOBAL_POSITION_INT` (msgid = 33)."""
struct MAVLinkGlobalPositionInt <: AbstractMAVLinkMessage
    time_boot_ms::UInt32
    lat::Int32          # deg * 1e7
    lon::Int32          # deg * 1e7
    alt::Int32          # mm MSL
    relative_alt::Int32 # mm
    vx::Int16           # cm/s North
    vy::Int16           # cm/s East
    vz::Int16           # cm/s Down
    hdg::UInt16         # cdeg (0..35999, 65535 = unknown)
end

"""MAVLink `VFR_HUD` (msgid = 74)."""
struct MAVLinkVfrHud <: AbstractMAVLinkMessage
    airspeed::Float32
    groundspeed::Float32
    alt::Float32
    climb::Float32
    heading::Int16
    throttle::UInt16
end

"""MAVLink `HIL_ACTUATOR_CONTROLS` (msgid = 93)."""
struct MAVLinkHilActuatorControls <: AbstractMAVLinkMessage
    time_usec::UInt64
    flags::UInt64
    controls::NTuple{16,Float32}
    mode::UInt8
end
function MAVLinkHilActuatorControls(;
    time_usec::Integer=0,
    flags::Integer=0,
    controls::AbstractVector=zeros(Float32, 16),
    mode::Integer=0,
)
    c = ntuple(i -> i <= length(controls) ? Float32(controls[i]) : 0.0f0, Val(16))
    return MAVLinkHilActuatorControls(UInt64(time_usec), UInt64(flags), c, UInt8(mode))
end

"""MAVLink `HIL_SENSOR` (msgid = 107)."""
struct MAVLinkHilSensor <: AbstractMAVLinkMessage
    time_usec::UInt64
    xacc::Float32
    yacc::Float32
    zacc::Float32
    xgyro::Float32
    ygyro::Float32
    zgyro::Float32
    xmag::Float32
    ymag::Float32
    zmag::Float32
    abs_pressure::Float32
    diff_pressure::Float32
    pressure_alt::Float32
    temperature::Float32
    fields_updated::UInt32
    id::UInt8
end

"""MAVLink `HIL_GPS` (msgid = 113)."""
struct MAVLinkHilGPS <: AbstractMAVLinkMessage
    time_usec::UInt64
    lat::Int32
    lon::Int32
    alt::Int32
    eph::UInt16
    epv::UInt16
    vel::UInt16
    vn::Int16
    ve::Int16
    vd::Int16
    cog::UInt16
    fix_type::UInt8
    satellites_visible::UInt8
    id::UInt8
    yaw::UInt16
end

"""MAVLink `HIL_STATE_QUATERNION` (msgid = 115)."""
struct MAVLinkHilStateQuaternion <: AbstractMAVLinkMessage
    time_usec::UInt64
    attitude_quaternion::NTuple{4,Float32}
    rollspeed::Float32
    pitchspeed::Float32
    yawspeed::Float32
    lat::Int32
    lon::Int32
    alt::Int32
    vx::Int16
    vy::Int16
    vz::Int16
    ind_airspeed::UInt16
    true_airspeed::UInt16
    xacc::Int16
    yacc::Int16
    zacc::Int16
end

"""Raw decoded MAVLink v2 packet."""
struct MAVLinkPacket
    seq::UInt8
    sysid::UInt8
    compid::UInt8
    msgid::UInt32
    payload::Vector{UInt8}
    incompat_flags::UInt8
    compat_flags::UInt8
end

function MAVLinkPacket(
    msgid::Integer,
    payload::Vector{UInt8};
    seq::Integer=0,
    sysid::Integer=1,
    compid::Integer=1,
    incompat_flags::Integer=0,
    compat_flags::Integer=0,
)
    return MAVLinkPacket(
        UInt8(seq & 0xFF), UInt8(sysid & 0xFF), UInt8(compid & 0xFF),
        UInt32(msgid & 0xFFFFFF), payload,
        UInt8(incompat_flags & 0xFF), UInt8(compat_flags & 0xFF),
    )
end

# ------------------------------------------------------------------------------
# Little-Endian Binary Helpers
# ------------------------------------------------------------------------------

@inline function _write_le!(buf::Vector{UInt8}, val::T) where {T<:Union{UInt8,Int8,UInt16,Int16,UInt32,Int32,UInt64,Int64,Float32,Float64}}
    v = htol(val)
    n = sizeof(T)
    old_len = length(buf)
    resize!(buf, old_len + n)
    GC.@preserve buf begin
        unsafe_store!(Ptr{T}(pointer(buf, old_len + 1)), v)
    end
    return buf
end

@inline function _read_le(buf::AbstractVector{UInt8}, offset::Int, ::Type{T}) where {T<:Union{UInt8,Int8,UInt16,Int16,UInt32,Int32,UInt64,Int64,Float32,Float64}}
    n = sizeof(T)
    (offset >= firstindex(buf) && offset + n - 1 <= lastindex(buf)) ||
        throw(BoundsError(buf, offset:(offset + n - 1)))
    val = Ref{T}()
    GC.@preserve val begin
        ptr = Ptr{UInt8}(pointer_from_objref(val))
        @inbounds for i in 1:n
            unsafe_store!(ptr + (i - 1), buf[offset + i - 1])
        end
    end
    return ltoh(val[])
end

function _pad_payload(payload::AbstractVector{UInt8}, target_len::Int)
    if length(payload) >= target_len
        return payload
    end
    out = zeros(UInt8, target_len)
    copyto!(out, 1, payload, 1, length(payload))
    return out
end

function _trim_v2_payload(payload::Vector{UInt8})
    n = length(payload)
    while n > 1 && payload[n] == 0x00
        n -= 1
    end
    return n == length(payload) ? payload : payload[1:n]
end

# ------------------------------------------------------------------------------
# Message <-> Payload Serialization
# ------------------------------------------------------------------------------

mavlink_msgid(::MAVLinkHeartbeat) = UInt32(0)
mavlink_msgid(::MAVLinkAttitude) = UInt32(30)
mavlink_msgid(::MAVLinkLocalPositionNED) = UInt32(32)
mavlink_msgid(::MAVLinkGlobalPositionInt) = UInt32(33)
mavlink_msgid(::MAVLinkVfrHud) = UInt32(74)
mavlink_msgid(::MAVLinkHilActuatorControls) = UInt32(93)
mavlink_msgid(::MAVLinkHilSensor) = UInt32(107)
mavlink_msgid(::MAVLinkHilGPS) = UInt32(113)
mavlink_msgid(::MAVLinkHilStateQuaternion) = UInt32(115)

function encode_payload(m::MAVLinkHeartbeat)
    buf = UInt8[]
    sizehint!(buf, 9)
    _write_le!(buf, m.custom_mode)
    _write_le!(buf, m.type)
    _write_le!(buf, m.autopilot)
    _write_le!(buf, m.base_mode)
    _write_le!(buf, m.system_status)
    _write_le!(buf, m.mavlink_version)
    return buf
end

function encode_payload(m::MAVLinkAttitude)
    buf = UInt8[]
    sizehint!(buf, 28)
    _write_le!(buf, m.time_boot_ms)
    _write_le!(buf, m.roll)
    _write_le!(buf, m.pitch)
    _write_le!(buf, m.yaw)
    _write_le!(buf, m.rollspeed)
    _write_le!(buf, m.pitchspeed)
    _write_le!(buf, m.yawspeed)
    return buf
end

function encode_payload(m::MAVLinkLocalPositionNED)
    buf = UInt8[]
    sizehint!(buf, 28)
    _write_le!(buf, m.time_boot_ms)
    _write_le!(buf, m.x)
    _write_le!(buf, m.y)
    _write_le!(buf, m.z)
    _write_le!(buf, m.vx)
    _write_le!(buf, m.vy)
    _write_le!(buf, m.vz)
    return buf
end

function encode_payload(m::MAVLinkGlobalPositionInt)
    buf = UInt8[]
    sizehint!(buf, 28)
    _write_le!(buf, m.time_boot_ms)
    _write_le!(buf, m.lat)
    _write_le!(buf, m.lon)
    _write_le!(buf, m.alt)
    _write_le!(buf, m.relative_alt)
    _write_le!(buf, m.vx)
    _write_le!(buf, m.vy)
    _write_le!(buf, m.vz)
    _write_le!(buf, m.hdg)
    return buf
end

function encode_payload(m::MAVLinkVfrHud)
    buf = UInt8[]
    sizehint!(buf, 20)
    _write_le!(buf, m.airspeed)
    _write_le!(buf, m.groundspeed)
    _write_le!(buf, m.alt)
    _write_le!(buf, m.climb)
    _write_le!(buf, m.heading)
    _write_le!(buf, m.throttle)
    return buf
end

function encode_payload(m::MAVLinkHilActuatorControls)
    buf = UInt8[]
    sizehint!(buf, 81)
    _write_le!(buf, m.time_usec)
    _write_le!(buf, m.flags)
    for i in 1:16
        _write_le!(buf, m.controls[i])
    end
    _write_le!(buf, m.mode)
    return buf
end

function encode_payload(m::MAVLinkHilSensor)
    buf = UInt8[]
    sizehint!(buf, 65)
    _write_le!(buf, m.time_usec)
    _write_le!(buf, m.xacc)
    _write_le!(buf, m.yacc)
    _write_le!(buf, m.zacc)
    _write_le!(buf, m.xgyro)
    _write_le!(buf, m.ygyro)
    _write_le!(buf, m.zgyro)
    _write_le!(buf, m.xmag)
    _write_le!(buf, m.ymag)
    _write_le!(buf, m.zmag)
    _write_le!(buf, m.abs_pressure)
    _write_le!(buf, m.diff_pressure)
    _write_le!(buf, m.pressure_alt)
    _write_le!(buf, m.temperature)
    _write_le!(buf, m.fields_updated)
    _write_le!(buf, m.id)
    return buf
end

function encode_payload(m::MAVLinkHilGPS)
    buf = UInt8[]
    sizehint!(buf, 39)
    _write_le!(buf, m.time_usec)
    _write_le!(buf, m.lat)
    _write_le!(buf, m.lon)
    _write_le!(buf, m.alt)
    _write_le!(buf, m.eph)
    _write_le!(buf, m.epv)
    _write_le!(buf, m.vel)
    _write_le!(buf, m.vn)
    _write_le!(buf, m.ve)
    _write_le!(buf, m.vd)
    _write_le!(buf, m.cog)
    _write_le!(buf, m.fix_type)
    _write_le!(buf, m.satellites_visible)
    _write_le!(buf, m.id)
    _write_le!(buf, m.yaw)
    return buf
end

function encode_payload(m::MAVLinkHilStateQuaternion)
    buf = UInt8[]
    sizehint!(buf, 64)
    _write_le!(buf, m.time_usec)
    for i in 1:4
        _write_le!(buf, m.attitude_quaternion[i])
    end
    _write_le!(buf, m.rollspeed)
    _write_le!(buf, m.pitchspeed)
    _write_le!(buf, m.yawspeed)
    _write_le!(buf, m.lat)
    _write_le!(buf, m.lon)
    _write_le!(buf, m.alt)
    _write_le!(buf, m.vx)
    _write_le!(buf, m.vy)
    _write_le!(buf, m.vz)
    _write_le!(buf, m.ind_airspeed)
    _write_le!(buf, m.true_airspeed)
    _write_le!(buf, m.xacc)
    _write_le!(buf, m.yacc)
    _write_le!(buf, m.zacc)
    return buf
end

"""
    encode_mavlink(pkt::MAVLinkPacket) -> Vector{UInt8}
    encode_mavlink(msg::AbstractMAVLinkMessage; seq=0, sysid=1, compid=1) -> Vector{UInt8}

Encode a MAVLink v2 packet or typed message into wire bytes with zero-trimmed payload
and X.25 CRC-16/MCRF4XX checksum.
"""
function encode_mavlink(pkt::MAVLinkPacket)
    crc_extra = mavlink_crc_extra(pkt.msgid)
    crc_extra === nothing && throw(ArgumentError("Unsupported MAVLink msgid $(pkt.msgid) (no CRC_EXTRA)"))

    trimmed = _trim_v2_payload(pkt.payload)
    plen = length(trimmed)
    plen <= 255 || throw(ArgumentError("MAVLink payload exceeds 255 bytes"))

    frame = Vector{UInt8}(undef, MAVLINK_V2_HEADER_LEN + plen + 2)
    frame[1] = MAVLINK_V2_STX
    frame[2] = UInt8(plen)
    frame[3] = pkt.incompat_flags
    frame[4] = pkt.compat_flags
    frame[5] = pkt.seq
    frame[6] = pkt.sysid
    frame[7] = pkt.compid
    frame[8] = UInt8(pkt.msgid & 0xFF)
    frame[9] = UInt8((pkt.msgid >> 8) & 0xFF)
    frame[10] = UInt8((pkt.msgid >> 16) & 0xFF)
    if plen > 0
        copyto!(frame, 11, trimmed, 1, plen)
    end

    crc = mavlink_crc16(@view(frame[2:(10 + plen)]); crc_extra=crc_extra)
    frame[11 + plen] = UInt8(crc & 0xFF)
    frame[12 + plen] = UInt8((crc >> 8) & 0xFF)
    return frame
end

function encode_mavlink(
    msg::AbstractMAVLinkMessage;
    seq::Integer=0,
    sysid::Integer=1,
    compid::Integer=1,
)
    pkt = MAVLinkPacket(mavlink_msgid(msg), encode_payload(msg); seq=seq, sysid=sysid, compid=compid)
    return encode_mavlink(pkt)
end

"""
    decode_mavlink(buf::AbstractVector{UInt8}) -> Union{Nothing, MAVLinkPacket}

Decode a MAVLink v2 frame from `buf`, verifying start byte `0xFD`, length, and CRC-16.
Returns `nothing` if the frame is invalid, incomplete, or has an unsupported `msgid`.
"""
function decode_mavlink(buf::AbstractVector{UInt8})
    length(buf) >= MAVLINK_V2_HEADER_LEN + 2 || return nothing
    buf[1] == MAVLINK_V2_STX || return nothing

    plen = Int(buf[2])
    incompat = buf[3]
    (incompat & ~0x01) == 0 || return nothing
    compat = buf[4]
    seq = buf[5]
    sysid = buf[6]
    compid = buf[7]
    msgid = UInt32(buf[8]) | (UInt32(buf[9]) << 8) | (UInt32(buf[10]) << 16)

    sig_len = (incompat & 0x01) != 0 ? 13 : 0
    total_len = MAVLINK_V2_HEADER_LEN + plen + 2 + sig_len
    length(buf) >= total_len || return nothing

    crc_extra = mavlink_crc_extra(msgid)
    crc_extra === nothing && return nothing

    expected_crc = mavlink_crc16(@view(buf[2:(10 + plen)]); crc_extra=crc_extra)
    rx_crc = UInt16(buf[11 + plen]) | (UInt16(buf[12 + plen]) << 8)
    expected_crc == rx_crc || return nothing

    payload = plen > 0 ? Vector{UInt8}(@view(buf[11:(10 + plen)])) : UInt8[]
    return MAVLinkPacket(seq, sysid, compid, msgid, payload, incompat, compat)
end

"""
    decode_mavlink_message(pkt::MAVLinkPacket) -> Union{Nothing, AbstractMAVLinkMessage}

Parse a `MAVLinkPacket` payload into its typed message struct (zero-padding trimmed v2 payloads).
"""
function decode_mavlink_message(pkt::MAVLinkPacket)
    id = pkt.msgid
    if id == 0
        p = _pad_payload(pkt.payload, 9)
        return MAVLinkHeartbeat(
            _read_le(p, 1, UInt32), p[5], p[6], p[7], p[8], p[9],
        )
    elseif id == 30
        p = _pad_payload(pkt.payload, 28)
        return MAVLinkAttitude(
            _read_le(p, 1, UInt32),
            _read_le(p, 5, Float32), _read_le(p, 9, Float32), _read_le(p, 13, Float32),
            _read_le(p, 17, Float32), _read_le(p, 21, Float32), _read_le(p, 25, Float32),
        )
    elseif id == 32
        p = _pad_payload(pkt.payload, 28)
        return MAVLinkLocalPositionNED(
            _read_le(p, 1, UInt32),
            _read_le(p, 5, Float32), _read_le(p, 9, Float32), _read_le(p, 13, Float32),
            _read_le(p, 17, Float32), _read_le(p, 21, Float32), _read_le(p, 25, Float32),
        )
    elseif id == 33
        p = _pad_payload(pkt.payload, 28)
        return MAVLinkGlobalPositionInt(
            _read_le(p, 1, UInt32),
            _read_le(p, 5, Int32), _read_le(p, 9, Int32), _read_le(p, 13, Int32), _read_le(p, 17, Int32),
            _read_le(p, 21, Int16), _read_le(p, 23, Int16), _read_le(p, 25, Int16), _read_le(p, 27, UInt16),
        )
    elseif id == 74
        p = _pad_payload(pkt.payload, 20)
        return MAVLinkVfrHud(
            _read_le(p, 1, Float32), _read_le(p, 5, Float32), _read_le(p, 9, Float32),
            _read_le(p, 13, Float32), _read_le(p, 17, Int16), _read_le(p, 19, UInt16),
        )
    elseif id == 93
        p = _pad_payload(pkt.payload, 81)
        t_us = _read_le(p, 1, UInt64)
        flags = _read_le(p, 9, UInt64)
        ctrls = ntuple(i -> _read_le(p, 17 + 4 * (i - 1), Float32), Val(16))
        mode = p[81]
        return MAVLinkHilActuatorControls(t_us, flags, ctrls, mode)
    elseif id == 107
        p = _pad_payload(pkt.payload, 65)
        return MAVLinkHilSensor(
            _read_le(p, 1, UInt64),
            _read_le(p, 9, Float32), _read_le(p, 13, Float32), _read_le(p, 17, Float32),
            _read_le(p, 21, Float32), _read_le(p, 25, Float32), _read_le(p, 29, Float32),
            _read_le(p, 33, Float32), _read_le(p, 37, Float32), _read_le(p, 41, Float32),
            _read_le(p, 45, Float32), _read_le(p, 49, Float32), _read_le(p, 53, Float32),
            _read_le(p, 57, Float32), _read_le(p, 61, UInt32), p[65],
        )
    elseif id == 113
        p = _pad_payload(pkt.payload, 39)
        return MAVLinkHilGPS(
            _read_le(p, 1, UInt64),
            _read_le(p, 9, Int32), _read_le(p, 13, Int32), _read_le(p, 17, Int32),
            _read_le(p, 21, UInt16), _read_le(p, 23, UInt16), _read_le(p, 25, UInt16),
            _read_le(p, 27, Int16), _read_le(p, 29, Int16), _read_le(p, 31, Int16),
            _read_le(p, 33, UInt16), p[35], p[36], p[37], _read_le(p, 38, UInt16),
        )
    elseif id == 115
        p = _pad_payload(pkt.payload, 64)
        q = ntuple(i -> _read_le(p, 9 + 4 * (i - 1), Float32), 4)
        return MAVLinkHilStateQuaternion(
            _read_le(p, 1, UInt64), q,
            _read_le(p, 25, Float32), _read_le(p, 29, Float32), _read_le(p, 33, Float32),
            _read_le(p, 37, Int32), _read_le(p, 41, Int32), _read_le(p, 45, Int32),
            _read_le(p, 49, Int16), _read_le(p, 51, Int16), _read_le(p, 53, Int16),
            _read_le(p, 55, UInt16), _read_le(p, 57, UInt16),
            _read_le(p, 59, Int16), _read_le(p, 61, Int16), _read_le(p, 63, Int16),
        )
    else
        return nothing
    end
end

# ------------------------------------------------------------------------------
# ASL.jl Physics -> MAVLink Message Converters
# ------------------------------------------------------------------------------

@inline _safe_time_boot_ms(t_ms::Unsigned) = UInt32(t_ms & 0xffffffff)
@inline _safe_time_boot_ms(t_ms::Integer) = UInt32(mod(Int128(t_ms), Int128(1) << 32))
@inline function _safe_int32(x::Real, lo::Float64=Float64(typemin(Int32)), hi::Float64=Float64(typemax(Int32)))
    isfinite(x) || throw(ArgumentError("MAVLink field must be finite, got $x"))
    return round(Int32, clamp(Float64(x), lo, hi))
end
@inline function _safe_uint16_yaw(x::Real)
    isfinite(x) || throw(ArgumentError("MAVLink yaw field must be finite, got $x"))
    return UInt16(clamp(round(Int, Float64(x)), 0, 65535))
end

"""Convert a `RigidBodyState` to a MAVLink `ATTITUDE` message (msgid = 30)."""
function mavlink_attitude(state::RigidBodyState, time_boot_ms::Integer)
    eul = state_euler(state)
    return MAVLinkAttitude(
        _safe_time_boot_ms(time_boot_ms),
        Float32(eul.phi), Float32(eul.theta), Float32(eul.psi),
        Float32(state.omega_b[1]), Float32(state.omega_b[2]), Float32(state.omega_b[3]),
    )
end

"""Convert a `RigidBodyState` to a MAVLink `LOCAL_POSITION_NED` message (msgid = 32)."""
function mavlink_local_position_ned(state::RigidBodyState, time_boot_ms::Integer)
    v_n = _dcm_n_from_b_quat(state.quat) * state.vel_b
    return MAVLinkLocalPositionNED(
        _safe_time_boot_ms(time_boot_ms),
        Float32(state.pos_n[1]), Float32(state.pos_n[2]), Float32(state.pos_n[3]),
        Float32(v_n[1]), Float32(v_n[2]), Float32(v_n[3]),
    )
end

"""Convert a `RigidBodyState` and geodetic origin `ref_lla` to a MAVLink `GLOBAL_POSITION_INT` message (msgid = 33)."""
function mavlink_global_position_int(
    state::RigidBodyState,
    ref_lla::GeodeticPosition,
    time_boot_ms::Integer,
)
    lla = ned_to_lla(state.pos_n, ref_lla)
    v_n = _dcm_n_from_b_quat(state.quat) * state.vel_b
    eul = state_euler(state)
    hdg_deg = mod(rad2deg(eul.psi), 360.0)
    return MAVLinkGlobalPositionInt(
        _safe_time_boot_ms(time_boot_ms),
        _safe_int32(rad2deg(lla.lat) * 1e7, -9.0e8, 9.0e8),
        _safe_int32(rad2deg(lla.lon) * 1e7, -1.8e9, 1.8e9),
        _safe_int32(lla.alt * 1000.0),
        _safe_int32((-state.pos_n[3]) * 1000.0),
        round(Int16, clamp(v_n[1] * 100.0, -32768.0, 32767.0)),
        round(Int16, clamp(v_n[2] * 100.0, -32768.0, 32767.0)),
        round(Int16, clamp(v_n[3] * 100.0, -32768.0, 32767.0)),
        UInt16(clamp(round(Int, hdg_deg * 100.0), 0, 35999)),
    )
end

"""Convert a `RigidBodyState` and `AirData` to a MAVLink `VFR_HUD` message (msgid = 74)."""
function mavlink_vfr_hud(state::RigidBodyState, ad::AirData; throttle_pct::Real=0.0)
    v_n = _dcm_n_from_b_quat(state.quat) * state.vel_b
    gs = hypot(v_n[1], v_n[2])
    eul = state_euler(state)
    hdg = Int16(mod(round(Int, mod(rad2deg(eul.psi), 360.0)), 360))
    return MAVLinkVfrHud(
        Float32(ad.airspeed),
        Float32(gs),
        Float32(-state.pos_n[3]),
        Float32(-v_n[3]),
        hdg,
        UInt16(clamp(round(Int, throttle_pct), 0, 100)),
    )
end

"""Build a MAVLink `HIL_SENSOR` message (msgid = 107) from IMU, magnetometer, baro, and air-data readings."""
function mavlink_hil_sensor(
    imu::IMUMeasurement,
    mag_b::AbstractVector,
    baro_alt::Real,
    ad::AirData,
    time_usec::Integer;
    abs_pressure_pa::Real=isa_atmosphere(baro_alt).pressure,
    temperature_c::Real=isa_atmosphere(baro_alt).temperature - 273.15,
    fields_updated::Integer=0x00001fff,
    id::Integer=0x00,
)
    # MAVLink HIL_SENSOR uses hPa (mbar) for pressures and Gauss for magnetometer
    abs_p_hpa = Float32(abs_pressure_pa / 100.0)
    diff_p_hpa = Float32(ad.qbar / 100.0)
    return MAVLinkHilSensor(
        UInt64(time_usec),
        Float32(imu.accel_b[1]), Float32(imu.accel_b[2]), Float32(imu.accel_b[3]),
        Float32(imu.gyro_b[1]), Float32(imu.gyro_b[2]), Float32(imu.gyro_b[3]),
        Float32(mag_b[1]), Float32(mag_b[2]), Float32(mag_b[3]),
        abs_p_hpa, diff_p_hpa, Float32(baro_alt), Float32(temperature_c),
        UInt32(fields_updated), UInt8(id),
    )
end

"""Build a MAVLink `HIL_GPS` message (msgid = 113) from a `GNSSMeasurement` and geodetic origin `ref_lla`."""
function mavlink_hil_gps(
    gnss::GNSSMeasurement,
    ref_lla::GeodeticPosition,
    time_usec::Integer;
    fix_type::Integer=3,
    satellites::Integer=10,
    eph_m::Real=1.0,
    epv_m::Real=1.5,
    id::Integer=0x00,
    yaw_cdeg::Integer=0,
)
    lla = ned_to_lla(gnss.pos_n, ref_lla)
    vn, ve, vd = gnss.vel_n[1], gnss.vel_n[2], gnss.vel_n[3]
    gs = hypot(vn, ve)
    cog_deg = gs > 0.1 ? mod(rad2deg(atan(ve, vn)), 360.0) : 0.0
    actual_fix = gnss.valid ? UInt8(fix_type) : UInt8(0)
    actual_sats = gnss.valid ? UInt8(satellites) : UInt8(0)
    return MAVLinkHilGPS(
        UInt64(time_usec),
        _safe_int32(rad2deg(lla.lat) * 1e7, -9.0e8, 9.0e8),
        _safe_int32(rad2deg(lla.lon) * 1e7, -1.8e9, 1.8e9),
        _safe_int32(lla.alt * 1000.0),
        UInt16(clamp(round(Int, eph_m * 100.0), 0, 65535)),
        UInt16(clamp(round(Int, epv_m * 100.0), 0, 65535)),
        UInt16(clamp(round(Int, gs * 100.0), 0, 65535)),
        round(Int16, clamp(vn * 100.0, -32768.0, 32767.0)),
        round(Int16, clamp(ve * 100.0, -32768.0, 32767.0)),
        round(Int16, clamp(vd * 100.0, -32768.0, 32767.0)),
        UInt16(clamp(round(Int, cog_deg * 100.0), 0, 35999)),
        actual_fix, actual_sats, UInt8(id), _safe_uint16_yaw(yaw_cdeg),
    )
end

"""Build a MAVLink `HIL_STATE_QUATERNION` ground-truth state message (msgid = 115)."""
function mavlink_hil_state_quaternion(
    state::RigidBodyState,
    ref_lla::GeodeticPosition,
    f_b::AbstractVector,
    ad::AirData,
    time_usec::Integer,
)
    lla = ned_to_lla(state.pos_n, ref_lla)
    v_n = _dcm_n_from_b_quat(state.quat) * state.vel_b
    q = ntuple(i -> Float32(state.quat[i]), 4)
    # milli-g conversion for xacc/yacc/zacc
    scale_mg = 1000.0 / G0
    return MAVLinkHilStateQuaternion(
        UInt64(time_usec), q,
        Float32(state.omega_b[1]), Float32(state.omega_b[2]), Float32(state.omega_b[3]),
        _safe_int32(rad2deg(lla.lat) * 1e7, -9.0e8, 9.0e8),
        _safe_int32(rad2deg(lla.lon) * 1e7, -1.8e9, 1.8e9),
        _safe_int32(lla.alt * 1000.0),
        round(Int16, clamp(v_n[1] * 100.0, -32768.0, 32767.0)),
        round(Int16, clamp(v_n[2] * 100.0, -32768.0, 32767.0)),
        round(Int16, clamp(v_n[3] * 100.0, -32768.0, 32767.0)),
        UInt16(clamp(round(Int, sqrt(max(0.0, 2.0 * ad.qbar / 1.225)) * 100.0), 0, 65535)),
        UInt16(clamp(round(Int, ad.airspeed * 100.0), 0, 65535)),
        round(Int16, clamp(f_b[1] * scale_mg, -32768.0, 32767.0)),
        round(Int16, clamp(f_b[2] * scale_mg, -32768.0, 32767.0)),
        round(Int16, clamp(f_b[3] * scale_mg, -32768.0, 32767.0)),
    )
end

# ------------------------------------------------------------------------------
# MAVLink UDP Bridge & Closed-Loop SITL Step
# ------------------------------------------------------------------------------

"""
    MAVLinkUDPBridge

Non-blocking UDP bridge for MAVLink v2 SITL / Telemetry using `Sockets.UDPSocket`
and an asynchronous receive channel.
"""
mutable struct MAVLinkUDPBridge
    sock::UDPSocket
    local_port::Int
    remote_ip::IPAddr
    remote_port::Int
    sysid::UInt8
    compid::UInt8
    seq::Threads.Atomic{UInt8}
    rx_channel::Channel{Vector{UInt8}}
    rx_task::Task
    rx_queued::Threads.Atomic{Int}
    closed::Threads.Atomic{Bool}
end

const _HOST_IP_CACHE = Dict{String,IPAddr}()
const _HOST_IP_LOCK = ReentrantLock()

function _resolve_ip(host::AbstractString)
    h = String(host)
    try
        return parse(IPAddr, h)
    catch
    end
    return lock(_HOST_IP_LOCK) do
        get!(_HOST_IP_CACHE, h) do
            getaddrinfo(h)
        end
    end
end

function _udp_local_port(sock::UDPSocket)::Int
    buf = zeros(UInt8, 128)
    len = Ref{Cint}(length(buf))
    rc = GC.@preserve sock buf ccall(
        :uv_udp_getsockname,
        Cint,
        (Ptr{Cvoid}, Ptr{UInt8}, Ptr{Cint}),
        sock.handle,
        buf,
        len,
    )
    rc == 0 || error("uv_udp_getsockname failed with code $rc")
    return GC.@preserve buf Int(ntoh(unsafe_load(Ptr{UInt16}(pointer(buf) + 2))))
end

"""
    open_mavlink_udp(; local_host="0.0.0.0", local_port=0, remote_host="127.0.0.1",
                       remote_port=14550, sysid=1, compid=1) -> MAVLinkUDPBridge

Bind a UDP socket on `local_host:local_port` (`local_port = 0` chooses an OS ephemeral port)
and start an async receive loop for MAVLink v2 packets.
"""
function open_mavlink_udp(;
    local_host::AbstractString="0.0.0.0",
    local_port::Integer=0,
    remote_host::AbstractString="127.0.0.1",
    remote_port::Integer=14550,
    sysid::Integer=1,
    compid::Integer=1,
)
    # Validate port/sysid/compid before binding socket or spawning reader task to avoid resource leaks
    (0 <= local_port <= 65535) || throw(ArgumentError("local_port must be in 0:65535, got $local_port"))
    (0 <= remote_port <= 65535) || throw(ArgumentError("remote_port must be in 0:65535, got $remote_port"))
    sysid_u8 = UInt8(sysid)
    compid_u8 = UInt8(compid)
    sock = UDPSocket()
    actual_port = Int(local_port)
    rip = try
        lip = _resolve_ip(local_host)
        bind(sock, lip, Int(local_port)) || error("Failed to bind UDP socket on $(local_host):$(local_port)")
        if actual_port == 0
            actual_port = _udp_local_port(sock)
        end
        _resolve_ip(remote_host)
    catch
        try
            close(sock)
        catch
        end
        rethrow()
    end

    ch = Channel{Vector{UInt8}}(256)
    rx_queued = Threads.Atomic{Int}(0)
    task = @async begin
        try
            while isopen(sock)
                _, data = recvfrom(sock)
                if !isempty(data)
                    if rx_queued[] >= 250 && isready(ch)
                        try
                            take!(ch)
                            Threads.atomic_sub!(rx_queued, 1)
                        catch
                        end
                    end
                    put!(ch, data)
                    Threads.atomic_add!(rx_queued, 1)
                end
            end
        catch
            # Socket closed cleanly or interrupted
        finally
            close(ch)
        end
    end

    return MAVLinkUDPBridge(
        sock, actual_port, rip, Int(remote_port),
        sysid_u8, compid_u8, Threads.Atomic{UInt8}(0x00), ch, task, rx_queued, Threads.Atomic{Bool}(false),
    )
end

"""Close the `MAVLinkUDPBridge` socket and background reader task."""
function close_mavlink_udp!(bridge::MAVLinkUDPBridge)
    if !Threads.atomic_xchg!(bridge.closed, true)
        try
            close(bridge.sock)
        catch
        end
        try
            close(bridge.rx_channel)
        catch
        end
    end
    return nothing
end

"""Send a MAVLink v2 message over UDP and increment the bridge sequence counter."""
function send_mavlink!(bridge::MAVLinkUDPBridge, msg::AbstractMAVLinkMessage)
    bridge.closed[] && error("MAVLinkUDPBridge is closed")
    seq_val = Threads.atomic_add!(bridge.seq, 0x01)
    bytes = encode_mavlink(msg; seq=seq_val, sysid=bridge.sysid, compid=bridge.compid)
    send(bridge.sock, bridge.remote_ip, bridge.remote_port, bytes)
    return length(bytes)
end

"""
    recv_mavlink!(bridge::MAVLinkUDPBridge; timeout_s=0.0)
        -> Union{Nothing, NamedTuple{(:packet, :message)}}

Poll or wait up to `timeout_s` seconds for an incoming MAVLink v2 packet.
Returns `nothing` if no valid packet arrives within the timeout.
"""
function recv_mavlink!(bridge::MAVLinkUDPBridge; timeout_s::Real=0.0)
    if timeout_s > 0 && !isready(bridge.rx_channel) && !bridge.closed[]
        t_end = time() + float(timeout_s)
        while !isready(bridge.rx_channel) && time() < t_end && !bridge.closed[]
            sleep(min(0.002, max(0.0, t_end - time())))
        end
    end
    while isready(bridge.rx_channel)
        data = try
            d = take!(bridge.rx_channel)
            Threads.atomic_sub!(bridge.rx_queued, 1)
            d
        catch e
            e isa InvalidStateException && return nothing
            rethrow()
        end
        pkt = decode_mavlink(data)
        if pkt !== nothing
            return (packet=pkt, message=decode_mavlink_message(pkt))
        end
    end
    return nothing
end

"""
    step_sitl_bridge!(bridge::MAVLinkUDPBridge, state::RigidBodyState,
                      model::AircraftModel, ref_lla::GeodeticPosition,
                      dt::Real, t::Real; ...) -> NamedTuple

Execute one closed-loop PX4/ArduPilot SITL simulation step over MAVLink UDP:
1. Evaluate air data, specific force, and optional sensor models (`IMUModel`, `GNSSReceiver`, `BaroAltimeter`, `MagnetometerModel`).
2. Send `HIL_SENSOR`, `HIL_GPS`, and `HIL_STATE_QUATERNION` to the autopilot.
3. Poll incoming `HIL_ACTUATOR_CONTROLS` (mapping `controls[1:4]` to `[aileron, elevator, rudder, throttle]`) or fall back to `default_controls`.
4. Advance `RigidBodyState` by `dt` via RK4 integration of `aircraft_rhs`.
"""
function step_sitl_bridge!(
    bridge::MAVLinkUDPBridge,
    state::RigidBodyState{T},
    model::AircraftModel,
    ref_lla::GeodeticPosition,
    dt::Real,
    t::Real;
    imu_model::Union{Nothing,IMUModel}=nothing,
    imu_state::Union{Nothing,IMUState}=nothing,
    gnss_model::Union{Nothing,GNSSReceiver}=nothing,
    baro_model::Union{Nothing,BaroAltimeter}=nothing,
    mag_model::Union{Nothing,MagnetometerModel}=nothing,
    mag_ref_n::AbstractVector=Vec3(0.22, 0.0, 0.44),
    default_controls::ControlDeflections=ControlDeflections(),
    default_throttle::Real=0.5,
    aileron_limit::Real=0.35,
    elevator_limit::Real=0.45,
    rudder_limit::Real=0.45,
    timeout_s::Real=0.0,
    rng::AbstractRNG=Random.default_rng(),
) where {T}
    dt_T = T(dt)
    isfinite(t) || throw(ArgumentError("step_sitl_bridge!: simulation time t must be finite, got $t"))
    t_us_f = max(0.0, float(t)) * 1e6
    t_usec = t_us_f >= Float64(typemax(UInt64)) ? typemax(UInt64) : round(UInt64, t_us_f)

    # 1. Poll any incoming actuator commands first (drain latest)
    act_msg = nothing
    rx = recv_mavlink!(bridge; timeout_s=timeout_s)
    while rx !== nothing
        if rx.message isa MAVLinkHilActuatorControls
            act_msg = rx.message
        end
        rx = recv_mavlink!(bridge; timeout_s=0.0)
    end

    ctrl, throttle = if act_msg !== nothing
        c = act_msg.controls
        (
            ControlDeflections(;
                aileron=clamp(Float64(c[1]), -1.0, 1.0) * aileron_limit,
                elevator=clamp(Float64(c[2]), -1.0, 1.0) * elevator_limit,
                rudder=clamp(Float64(c[3]), -1.0, 1.0) * rudder_limit,
            ),
            clamp(Float64(c[4]), 0.0, 1.0),
        )
    else
        (default_controls, Float64(default_throttle))
    end

    # 2. Compute sensors & specific force at current state
    h = -state.pos_n[3]
    atm = isa_atmosphere(h)
    ad = air_data(state.vel_b, atm)
    x0 = pack_state(state)
    k1 = aircraft_rhs(x0, model, ctrl, throttle, t)
    deriv0 = unpack_state(k1)
    C_nb = _dcm_n_from_b_quat(state.quat)
    C_bn = transpose(C_nb)
    g_n = Vec3(0.0, 0.0, G0)
    # Specific force f_b = v_dot + omega x v - C_bn * g_n
    f_true_b = deriv0.vel_b + cross(state.omega_b, state.vel_b) - C_bn * g_n

    imu_meas, next_imu_state = if imu_model !== nothing
        st = imu_state === nothing ? IMUState(imu_model) : imu_state
        sample_imu(imu_model, f_true_b, state.omega_b, st, dt; rng=rng)
    else
        IMUMeasurement{Float64}(Vec3(f_true_b), Vec3(state.omega_b)), imu_state
    end

    baro_alt = baro_model !== nothing ? sample_baro(baro_model, state.pos_n; rng=rng) : Float64(h)
    mag_b = if mag_model !== nothing
        sample_magnetometer(mag_model, state.quat; rng=rng)
    else
        C_bn * Vec3(mag_ref_n[1], mag_ref_n[2], mag_ref_n[3])
    end

    v_n = C_nb * state.vel_b
    gnss_meas = if gnss_model !== nothing
        sample_gnss(gnss_model, state.pos_n, v_n, t; rng=rng)
    else
        GNSSMeasurement{Float64}(Vec3(state.pos_n), Vec3(v_n), true)
    end

    # 3. Transmit HIL_SENSOR, HIL_GPS, HIL_STATE_QUATERNION
    send_mavlink!(bridge, mavlink_hil_sensor(imu_meas, mag_b, baro_alt, ad, t_usec))
    send_mavlink!(bridge, mavlink_hil_gps(gnss_meas, ref_lla, t_usec))
    send_mavlink!(bridge, mavlink_hil_state_quaternion(state, ref_lla, f_true_b, ad, t_usec))

    # 4. RK4 integration of 6-DOF aircraft dynamics
    k2 = aircraft_rhs(x0 + (dt_T / 2) * k1, model, ctrl, throttle, t + dt_T / 2)
    k3 = aircraft_rhs(x0 + (dt_T / 2) * k2, model, ctrl, throttle, t + dt_T / 2)
    k4 = aircraft_rhs(x0 + dt_T * k3, model, ctrl, throttle, t + dt_T)
    x_next = x0 + (dt_T / 6) * (k1 + 2 * k2 + 2 * k3 + k4)
    q_raw = SVector{4,T}(x_next[7], x_next[8], x_next[9], x_next[10])
    qn = norm(q_raw)
    q_unit = qn > T(1e-12) ? (q_raw / qn) : SVector{4,T}(one(T), zero(T), zero(T), zero(T))
    next_state = RigidBodyState{T}(
        Vec3{T}(x_next[1], x_next[2], x_next[3]),
        Vec3{T}(x_next[4], x_next[5], x_next[6]),
        q_unit,
        Vec3{T}(x_next[11], x_next[12], x_next[13]),
    )

    return (
        state=next_state,
        controls=ctrl,
        throttle=throttle,
        actuator_msg=act_msg,
        imu_state=next_imu_state,
    )
end

# ------------------------------------------------------------------------------
# FlightGear FGNetFDM (Version 24, Big-Endian 408-Byte UDP Packet)
# ------------------------------------------------------------------------------

const FG_NET_FDM_VERSION = UInt32(24)

"""
    FGNetFDM

FlightGear `FGNetFDM` (version 24) binary UDP structure (408 bytes big-endian)
for real-time 3D flight visualization via `--native-fdm=socket,in,60,,5500,udp`.
"""
struct FGNetFDM
    version::UInt32
    padding::UInt32
    longitude::Float64   # rad
    latitude::Float64    # rad
    altitude::Float64    # m MSL
    agl::Float32         # m AGL
    phi::Float32         # rad
    theta::Float32       # rad
    psi::Float32         # rad
    alpha::Float32       # rad
    beta::Float32        # rad
    phidot::Float32      # rad/s
    thetadot::Float32    # rad/s
    psidot::Float32      # rad/s
    vcas::Float32        # knots
    climb_rate::Float32  # ft/s
    v_north::Float32     # ft/s
    v_east::Float32      # ft/s
    v_down::Float32      # ft/s
    v_body_u::Float32    # ft/s
    v_body_v::Float32    # ft/s
    v_body_w::Float32    # ft/s
    A_X_pilot::Float32   # ft/s^2
    A_Y_pilot::Float32   # ft/s^2
    A_Z_pilot::Float32   # ft/s^2
    stall_warning::Float32
    slip_deg::Float32
    num_engines::UInt32
    eng_state::NTuple{4,UInt32}
    rpm::NTuple{4,Float32}
    fuel_flow::NTuple{4,Float32}
    fuel_px::NTuple{4,Float32}
    egt::NTuple{4,Float32}
    cht::NTuple{4,Float32}
    mp_osi::NTuple{4,Float32}
    tit::NTuple{4,Float32}
    oil_temp::NTuple{4,Float32}
    oil_px::NTuple{4,Float32}
    num_tanks::UInt32
    fuel_quantity::NTuple{4,Float32}
    num_wheels::UInt32
    wow::NTuple{3,UInt32}
    gear_pos::NTuple{3,Float32}
    gear_steer::NTuple{3,Float32}
    gear_compression::NTuple{3,Float32}
    cur_time::UInt32
    warp::Int32
    visibility::Float32
    elevator::Float32
    elevator_trim_tab::Float32
    left_flap::Float32
    right_flap::Float32
    left_aileron::Float32
    right_aileron::Float32
    rudder::Float32
    nose_wheel::Float32
    speedbrake::Float32
    spoilers::Float32
end

@inline function _write_be!(buf::Vector{UInt8}, val::T) where {T<:Union{UInt32,Int32,Float32,Float64}}
    v = hton(val)
    n = sizeof(T)
    old_len = length(buf)
    resize!(buf, old_len + n)
    GC.@preserve buf begin
        unsafe_store!(Ptr{T}(pointer(buf, old_len + 1)), v)
    end
    return buf
end

@inline function _read_be(buf::AbstractVector{UInt8}, offset::Int, ::Type{T}) where {T<:Union{UInt32,Int32,Float32,Float64}}
    n = sizeof(T)
    (offset >= firstindex(buf) && offset + n - 1 <= lastindex(buf)) ||
        throw(BoundsError(buf, offset:(offset + n - 1)))
    val = Ref{T}()
    GC.@preserve val begin
        ptr = Ptr{UInt8}(pointer_from_objref(val))
        @inbounds for i in 1:n
            unsafe_store!(ptr + (i - 1), buf[offset + i - 1])
        end
    end
    return ntoh(val[])
end

"""
    pack_fg_net_fdm(state::RigidBodyState, ref_lla::GeodeticPosition,
                    controls::ControlDeflections=ControlDeflections();
                    throttle=0.5, cur_time=0, rpm=2400.0,
                    aileron_limit=0.35, elevator_limit=0.45, rudder_limit=0.45,
                    flap_limit=0.7, speedbrake_limit=1.0) -> FGNetFDM

Convert `ASL.jl` `RigidBodyState` (SI/NED/FRD) and `ControlDeflections` into a FlightGear `FGNetFDM` packet,
normalizing surface deflections to FlightGear's `[-1, 1]` / `[0, 1]` conventions.
"""
function pack_fg_net_fdm(
    state::RigidBodyState,
    ref_lla::GeodeticPosition,
    controls::ControlDeflections=ControlDeflections();
    throttle::Real=0.5,
    cur_time::Integer=0,
    rpm::Real=2400.0,
    gear_down::Bool=true,
    agl_offset::Real=0.0,
    aileron_limit::Real=0.35,
    elevator_limit::Real=0.45,
    rudder_limit::Real=0.45,
    flap_limit::Real=0.7,
    speedbrake_limit::Real=1.0,
)
    lla = ned_to_lla(state.pos_n, ref_lla)
    eul = state_euler(state)
    atm = isa_atmosphere(-state.pos_n[3])
    ad = air_data(state.vel_b, atm)
    er = euler_rates(eul, state.omega_b)
    v_n = _dcm_n_from_b_quat(state.quat) * state.vel_b

    m_to_ft = 1.0 / 0.3048
    mps_to_kts = 1.9438444924406048
    g_ft = G0 * m_to_ft

    ele_norm = Float32(clamp(controls.elevator / elevator_limit, -1.0, 1.0))
    ail_norm = Float32(clamp(controls.aileron / aileron_limit, -1.0, 1.0))
    rud_norm = Float32(clamp(controls.rudder / rudder_limit, -1.0, 1.0))
    flp_norm = Float32(clamp(controls.flaps / flap_limit, 0.0, 1.0))
    sb_norm  = Float32(clamp(controls.speedbrake / speedbrake_limit, 0.0, 1.0))

    return FGNetFDM(
        FG_NET_FDM_VERSION, UInt32(0),
        Float64(lla.lon), Float64(lla.lat), Float64(lla.alt),
        Float32(max(0.0, -state.pos_n[3] - agl_offset)),
        Float32(eul.phi), Float32(eul.theta), Float32(eul.psi),
        Float32(ad.alpha), Float32(ad.beta),
        Float32(er[1]), Float32(er[2]), Float32(er[3]),
        Float32(sqrt(max(0.0, 2.0 * ad.qbar / 1.225)) * mps_to_kts),
        Float32(-v_n[3] * m_to_ft),
        Float32(v_n[1] * m_to_ft), Float32(v_n[2] * m_to_ft), Float32(v_n[3] * m_to_ft),
        Float32(state.vel_b[1] * m_to_ft), Float32(state.vel_b[2] * m_to_ft), Float32(state.vel_b[3] * m_to_ft),
        0.0f0, 0.0f0, Float32(-g_ft),
        0.0f0, Float32(rad2deg(ad.beta)),
        UInt32(1),
        (UInt32(2), UInt32(0), UInt32(0), UInt32(0)),
        (Float32(rpm * clamp(0.2 + 0.8 * throttle, 0.0, 1.0)), 0.0f0, 0.0f0, 0.0f0),
        (0.0f0, 0.0f0, 0.0f0, 0.0f0),
        (0.0f0, 0.0f0, 0.0f0, 0.0f0),
        (0.0f0, 0.0f0, 0.0f0, 0.0f0),
        (0.0f0, 0.0f0, 0.0f0, 0.0f0),
        (0.0f0, 0.0f0, 0.0f0, 0.0f0),
        (0.0f0, 0.0f0, 0.0f0, 0.0f0),
        (0.0f0, 0.0f0, 0.0f0, 0.0f0),
        (0.0f0, 0.0f0, 0.0f0, 0.0f0),
        UInt32(1), (100.0f0, 0.0f0, 0.0f0, 0.0f0),
        UInt32(3), (UInt32(0), UInt32(0), UInt32(0)),
        gear_down ? (1.0f0, 1.0f0, 1.0f0) : (0.0f0, 0.0f0, 0.0f0),
        (0.0f0, 0.0f0, 0.0f0), (0.0f0, 0.0f0, 0.0f0),
        _safe_time_boot_ms(cur_time), Int32(0), 20000.0f0,
        ele_norm, 0.0f0, flp_norm, flp_norm,
        ail_norm, -ail_norm,
        rud_norm, 0.0f0, sb_norm, 0.0f0,
    )
end

"""Encode `FGNetFDM` into its 408-byte big-endian UDP payload."""
function encode_fg_net_fdm(fdm::FGNetFDM)
    buf = UInt8[]
    sizehint!(buf, 408)
    _write_be!(buf, fdm.version); _write_be!(buf, fdm.padding)
    _write_be!(buf, fdm.longitude); _write_be!(buf, fdm.latitude); _write_be!(buf, fdm.altitude)
    _write_be!(buf, fdm.agl); _write_be!(buf, fdm.phi); _write_be!(buf, fdm.theta); _write_be!(buf, fdm.psi)
    _write_be!(buf, fdm.alpha); _write_be!(buf, fdm.beta)
    _write_be!(buf, fdm.phidot); _write_be!(buf, fdm.thetadot); _write_be!(buf, fdm.psidot)
    _write_be!(buf, fdm.vcas); _write_be!(buf, fdm.climb_rate)
    _write_be!(buf, fdm.v_north); _write_be!(buf, fdm.v_east); _write_be!(buf, fdm.v_down)
    _write_be!(buf, fdm.v_body_u); _write_be!(buf, fdm.v_body_v); _write_be!(buf, fdm.v_body_w)
    _write_be!(buf, fdm.A_X_pilot); _write_be!(buf, fdm.A_Y_pilot); _write_be!(buf, fdm.A_Z_pilot)
    _write_be!(buf, fdm.stall_warning); _write_be!(buf, fdm.slip_deg)
    _write_be!(buf, fdm.num_engines)
    for x in fdm.eng_state; _write_be!(buf, x); end
    for tup in (fdm.rpm, fdm.fuel_flow, fdm.fuel_px, fdm.egt, fdm.cht, fdm.mp_osi, fdm.tit, fdm.oil_temp, fdm.oil_px)
        for x in tup; _write_be!(buf, x); end
    end
    _write_be!(buf, fdm.num_tanks)
    for x in fdm.fuel_quantity; _write_be!(buf, x); end
    _write_be!(buf, fdm.num_wheels)
    for x in fdm.wow; _write_be!(buf, x); end
    for tup in (fdm.gear_pos, fdm.gear_steer, fdm.gear_compression)
        for x in tup; _write_be!(buf, x); end
    end
    _write_be!(buf, fdm.cur_time); _write_be!(buf, fdm.warp); _write_be!(buf, fdm.visibility)
    _write_be!(buf, fdm.elevator); _write_be!(buf, fdm.elevator_trim_tab)
    _write_be!(buf, fdm.left_flap); _write_be!(buf, fdm.right_flap)
    _write_be!(buf, fdm.left_aileron); _write_be!(buf, fdm.right_aileron)
    _write_be!(buf, fdm.rudder); _write_be!(buf, fdm.nose_wheel)
    _write_be!(buf, fdm.speedbrake); _write_be!(buf, fdm.spoilers)
    return buf
end

"""Decode a 408-byte big-endian `FGNetFDM` UDP packet."""
function decode_fg_net_fdm(buf::AbstractVector{UInt8})
    length(buf) == 408 || throw(ArgumentError("FGNetFDM packet must be 408 bytes, got $(length(buf))"))
    off = Ref(1)
    rd(::Type{T}) where {T} = begin
        v = _read_be(buf, off[], T)
        off[] += sizeof(T)
        v
    end
    rd4(::Type{T}) where {T} = ntuple(_ -> rd(T), 4)
    rd3(::Type{T}) where {T} = ntuple(_ -> rd(T), 3)

    return FGNetFDM(
        rd(UInt32), rd(UInt32),
        rd(Float64), rd(Float64), rd(Float64),
        rd(Float32), rd(Float32), rd(Float32), rd(Float32),
        rd(Float32), rd(Float32),
        rd(Float32), rd(Float32), rd(Float32),
        rd(Float32), rd(Float32),
        rd(Float32), rd(Float32), rd(Float32),
        rd(Float32), rd(Float32), rd(Float32),
        rd(Float32), rd(Float32), rd(Float32),
        rd(Float32), rd(Float32),
        rd(UInt32),
        rd4(UInt32),
        rd4(Float32), rd4(Float32), rd4(Float32), rd4(Float32), rd4(Float32),
        rd4(Float32), rd4(Float32), rd4(Float32), rd4(Float32),
        rd(UInt32), rd4(Float32),
        rd(UInt32), rd3(UInt32), rd3(Float32), rd3(Float32), rd3(Float32),
        rd(UInt32), rd(Int32), rd(Float32),
        rd(Float32), rd(Float32), rd(Float32), rd(Float32),
        rd(Float32), rd(Float32), rd(Float32), rd(Float32),
        rd(Float32), rd(Float32),
    )
end

"""Send an `FGNetFDM` packet over UDP to FlightGear (`host:port`)."""
function send_fg_net_fdm!(sock::UDPSocket, host::AbstractString, port::Integer, fdm::FGNetFDM)
    bytes = encode_fg_net_fdm(fdm)
    send(sock, _resolve_ip(host), Int(port), bytes)
    return length(bytes)
end
