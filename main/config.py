class Config:
    input_folder = "input-mzml"
    output_folder = "output"
    # pipeline control
    run_ecn = False   # True or False
    run_stepF = False  # True or False

    # default resp
    pc_resp_default = {"sn1": 0.367, "sn2": 0.362, "sn2C": 0.271}
    #7600: "sn1": 0.367, "sn2": 0.362, "sn2C": 0.271 ;
    #8600:"sn1": 0.255, "sn2": 0.418, "sn2C": 0.327
    pe_resp_default = {"sn1": 0.474, "sn2": 0.452, "sn2C": 0.074}
    #7600: "sn1": 0.474, "sn2": 0.452, "sn2C": 0.074 ;
    #8600 "sn1": 0.373, "sn2": 0.595, "sn2C": 0.0319
    dg_resp_default = {"sn1": 0.511, "sn2": 0.462, "sn2C": 0.027}
    #7600: "sn1": 0.511, "sn2": 0.462, "sn2C": 0.027 ;
    #8600 "sn1": 0.526, "sn2": 0.449, "sn2C": 0.0243
    tg_resp_default = {"sn2": 0.183, "sn1": 0.454, "sn3": 0.454, "sn1C": 0.363, "sn3C": 0.363}
    #7600: "sn2": 0.183, "sn1": 0.454, "sn3": 0.454, "sn1C": 0.363, "sn3C": 0.363 ;
    #8600 "sn2":0.145,"sn1":0.409,"sn3":0.409,"sn1C":0.447,"sn3C":0.447

    # step1 parameters ====================
    mz_tolerance = 0.01
    min_peak_height = 100
    snr_threshold = 3

if __name__ == "__main__":
    from Summary import run_pipeline
    run_pipeline(Config.input_folder, Config.output_folder)





