workflow PRS_MENDEL {

    main:

    // Validación mínima de parámetros (provisional: pasará a INPUT_CHECK)
    if (!params.input) {
        error "ERROR: An input is required. Please use --input <file>"
    }

    ch_input = channel.fromPath(params.input, checkIfExists: true)

    ch_input.view { "Input detected: ${it}" }
}