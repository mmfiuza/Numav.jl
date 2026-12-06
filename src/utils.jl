# Copyright (c) 2026 Matheus Machado Fiuza <matheusmachadofiuza@gmail.com>

# This file has various useful stuff.

# include dependencies
import Interpolations
import DelimitedFiles

# type aliases
const Fdpq = Union{Function, Number, AbstractString}

function _read_fdpq_table(filename::AbstractString)
    data = DelimitedFiles.readdlm(filename, ',')
    freq = Float64.(data[:, 1])
    fdpqv = Complex.(Float64.(data[:, 2]), Float64.(data[:, 3]))
    return (freq, fdpqv)
end

function _fdpq_to_function(fdpq::Fdpq)::Function
    if fdpq isa Number
        return (_ -> fdpq)
    elseif fdpq isa AbstractString
        intrp = Interpolations.linear_interpolation(_read_fdpq_table(fdpq)...) 
        return (x -> intrp(x))
    elseif fdpq isa Function
        return fdpq
    end
    throw(ArgumentError("Invalid type of physical quantity"))
end

function _cubic_range(start::Real, stop::Real, length::Integer)
    @assert length != 0 && length != 1
    x = range(0, 1, length=length)
    return @. cbrt( start^3 + (stop^3 - start^3) * x );
end

function _log_range(start::Real, stop::Real, length::Integer)
    @assert length != 0 && length != 1
    @assert start > 0 && stop > 0
    v = exp.(range(log(start), log(stop), length=length))
    v[begin] = start
    v[end] = stop
    return v
end

function _throw_simulation_not_applicable()
    throw(ArgumentError("Function not applicable to the simulation type"))
    return nothing
end 

# Runs `cmd` and returns its stdout, or "" if it fails or exceeds `timeout`
# seconds. Never throws.
function _read_cmd_output(cmd::Cmd; timeout::Real = 2.0)::String
    try
        Sys.which(cmd.exec[1]) === nothing && return ""
        out = Pipe()
        proc = run(
            pipeline(ignorestatus(cmd), stdout = out, stderr = devnull);
            wait = false,
        )
        close(out.in)
        timer = Timer(_ -> process_running(proc) && kill(proc), timeout)
        output = read(out, String)
        wait(proc)
        close(timer)
        return output
    catch
        return ""
    end
end

# Best-effort detection of the operating system's dark mode. Returns `false`
# (light) when the setting cannot be determined.
function _os_prefers_dark()::Bool
    windows_query = `reg query
        'HKCU\Software\Microsoft\Windows\CurrentVersion\Themes\Personalize'
        /v AppsUseLightTheme`
    windows_dark = r"AppsUseLightTheme\s+REG_DWORD\s+0x0\b"
    if Sys.isapple()
        out = _read_cmd_output(`defaults read -g AppleInterfaceStyle`)
        return occursin("dark", lowercase(out))
    elseif Sys.iswindows()
        return occursin(windows_dark, _read_cmd_output(windows_query))
    elseif Sys.islinux()
        out = _read_cmd_output(
            `gsettings get org.gnome.desktop.interface color-scheme`
        )
        occursin("prefer-dark", out) && return true
        # WSL: ask Windows through interop
        wsl_query = Cmd(["reg.exe"; windows_query.exec[2:end]])
        return occursin(windows_dark, _read_cmd_output(wsl_query))
    end
    return false
end

# Resolves the `theme` keyword of the plotting functions to a Bool (true for
# dark).
function _is_dark_theme(theme::Option)::Bool
    if theme === Automatic
        return _os_prefers_dark()
    elseif theme === Dark
        return true
    elseif theme === Light
        return false
    end
    throw(ArgumentError(
        "`theme` must be `Automatic`, `Light` or `Dark`, got `$(theme)`."
    ))
end
