# InstallShellEnv.cmake — runs at `cmake --install` time (install(SCRIPT ...)).
#
# Writes the runtime-data pointer into the user's shell startup file:
#
#     export PHAMETRON="<prefix>/config"
#
# (fish: `set -gx PHAMETRON "<prefix>/config"`). The startup file is chosen
# from the user's login shell ($SHELL):
#     zsh  -> ~/.zshrc
#     bash -> ~/.bashrc
#     fish -> ~/.config/fish/config.fish
#     other -> ~/.profile
#
# The lines are wrapped in a delimited block and replaced on re-install, so
# running the installer twice does not duplicate entries and a new prefix
# updates the existing block.
#
# Skipped when:
#   - DESTDIR is set (packaging: the user's home must not be touched)
#   - PHAMETRON_SKIP_SHELL_ENV=1 (opt-out for scripted installs / CI)
#   - HOME is unset

if(NOT "$ENV{DESTDIR}" STREQUAL "")
    message(STATUS "phametron: DESTDIR set — skipping shell startup file update")
elseif("$ENV{PHAMETRON_SKIP_SHELL_ENV}" STREQUAL "1")
    message(STATUS "phametron: PHAMETRON_SKIP_SHELL_ENV=1 — skipping shell startup file update")
elseif("$ENV{HOME}" STREQUAL "")
    message(STATUS "phametron: HOME unset — skipping shell startup file update")
else()
    set(phametron_config_dir "${CMAKE_INSTALL_PREFIX}/config")

    # --- detect the shell from $SHELL (fall back to existing rc files) -----
    set(shell_name "")
    if(DEFINED ENV{SHELL} AND NOT "$ENV{SHELL}" STREQUAL "")
        get_filename_component(shell_name "$ENV{SHELL}" NAME)
        string(TOLOWER "${shell_name}" shell_name)
    endif()
    if(shell_name STREQUAL "")
        if(EXISTS "$ENV{HOME}/.zshrc")
            set(shell_name "zsh")
        elseif(EXISTS "$ENV{HOME}/.bashrc")
            set(shell_name "bash")
        elseif(EXISTS "$ENV{HOME}/.config/fish/config.fish")
            set(shell_name "fish")
        else()
            set(shell_name "sh")
        endif()
    endif()

    if(shell_name MATCHES "zsh")
        set(rc_file "$ENV{HOME}/.zshrc")
        set(env_line "export PHAMETRON=\"${phametron_config_dir}\"")
    elseif(shell_name MATCHES "bash")
        set(rc_file "$ENV{HOME}/.bashrc")
        set(env_line "export PHAMETRON=\"${phametron_config_dir}\"")
    elseif(shell_name MATCHES "fish")
        set(rc_file "$ENV{HOME}/.config/fish/config.fish")
        set(env_line "set -gx PHAMETRON \"${phametron_config_dir}\"")
    else()
        set(rc_file "$ENV{HOME}/.profile")
        set(env_line "export PHAMETRON=\"${phametron_config_dir}\"")
    endif()

    # --- update the rc file: replace our block, or append a fresh one ------
    set(begin_marker "# >>> phametron >>>")
    set(end_marker "# <<< phametron <<<")
    set(block "${begin_marker}\n${env_line}\n${end_marker}")

    set(content "")
    if(EXISTS "${rc_file}")
        file(READ "${rc_file}" content)
    endif()

    string(FIND "${content}" "${begin_marker}" marker_pos)
    if(marker_pos GREATER -1)
        # Replace the existing block (new prefix or shell syntax).
        string(REGEX REPLACE
            "# >>> phametron >>>\n[^\n]*\n# <<< phametron <<<"
            "${block}" content "${content}")
    else()
        if(NOT content STREQUAL "")
            # Separate from existing content with a newline.
            string(LENGTH "${content}" content_len)
            math(EXPR last_index "${content_len} - 1")
            string(SUBSTRING "${content}" ${last_index} 1 last_char)
            if(NOT last_char STREQUAL "\n")
                string(APPEND content "\n")
            endif()
        endif()
        string(APPEND content "${block}\n")
    endif()

    get_filename_component(rc_dir "${rc_file}" DIRECTORY)
    if(NOT EXISTS "${rc_dir}")
        file(MAKE_DIRECTORY "${rc_dir}")
    endif()
    file(WRITE "${rc_file}" "${content}")

    message(STATUS "phametron: set PHAMETRON=${phametron_config_dir} in ${rc_file}")
    message(STATUS "phametron: open a new terminal or run: source ${rc_file}")
endif()
