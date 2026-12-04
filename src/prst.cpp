
#include <cmath>
#include <string.h>
#include <signal.h>

#include "arithmetic.h"
#include "exception.h"
#include "config.h"
#include "inputnum.h"
#include "file.h"
#include "logging.h"
#include "task.h"

#include "prst.h"
#include "fermat.h"
#include "proof.h"
#include "pocklington.h"
#include "morrison.h"
#include "order.h"
#include "testing.h"
#include "batch.h"
#include "support.h"
#include "version.h"

#ifdef BOINC
int boinc_main(int argc, char *argv[]);
#endif
#ifdef NETPRST
int net_main(int argc, char *argv[]);
#endif

using namespace arithmetic;

void sigterm_handler(int signo)
{
    Task::abort();
    printf("Terminating...\n");
    signal(signo, sigterm_handler);
}

int main(int argc, char *argv[])
{
    signal(SIGTERM, sigterm_handler);
    signal(SIGINT, sigterm_handler);
    setvbuf(stdout, NULL, _IONBF, 0);
#if defined(_MSC_VER) && !defined(_DEBUG)
    _set_error_mode(_OUT_TO_STDERR);
    _set_abort_behavior(0, _CALL_REPORTFAULT);
#endif

    File::FILE_APPID = 4;
    // -1 test metadata
    //  0 number
    //  1 checkpoint
    //  2 strong check checkpoint
    //  3 proof product
    //  4 certificate
    //  5 strong check placeholder
    //  6 proof checkpoint
    //  8 serialized checkpoint
    //  9 LucasV checkpoint
    // 10 LucasUV checkpoint
    // 11 LucasUV strong check checkpoint

    Options options;
    int proof_op = Proof::NO_OP;
    int proof_count = 0;
    std::string proof_cert;
    std::string proof_pack;
    bool proof_keep = false;
    bool supportLLR2 = false;
    std::vector<Giant> factors;
    InputNum input;
    bool show_info = false;
    bool trial_division = false;
    int log_level = Logging::LEVEL_WARNING;
    std::string log_file;
    bool log_prime = false;

    Config cnfg;
    cnfg
        .value_string("-arithmetic", ' ', options.Arithmetic)
        .check("-arithmetic", options.Arithmetic, " ")
        .value_number("-t", 0, options.thread_count, 1, 256)
        .value_number("-t", ' ', options.thread_count, 1, 256)
        .value_number("-spin", ' ', options.spin_threads, 0, 256)
        .value_string("-cpu", ' ', options.instructions)
        .value_number("-gpu", ' ', options.device_id)
        .value_number("-fft", '+', options.next_transform, 0, 5)
        .group("-fft")
            .value_number("+", 0, options.next_transform, 0, 5)
            .value_number("safety", ' ', options.safety_margin, -10.0, 10.0)
            .check("generic", options.force_mod_type, 1)
            .check("info", options.information_only, true)
            .end()
        .group("-proof")
            .exclusive()
                .ex_case()
                    .value_number("save", ' ', proof_count, 2, 1048576)
                        .on_check(proof_op, Proof::SAVE)
                .optional()
                    .list("name", ' ', ' ')
                        .value_string(options.ProofPointFilename)
                        .value_string(options.ProofProductFilename)
                        .end()
                    .value_string("pack", ' ', proof_pack)
                    .check("keep", proof_keep, true)
                    .value_enum("write", ' ', options.ProofPointWriteMode, Enum<bool>().add("fast", false).add("small", true))
                    .end()
                .ex_case()
                    .value_number("build", ' ', proof_count, 2, 1048576)
                        .on_check(proof_op, Proof::BUILD)
                .optional()
                    .list("name", ' ', ' ')
                        .value_string(options.ProofPointFilename)
                        .value_string(options.ProofProductFilename)
                        .end()
                    .value_string("cert", ' ', proof_cert)
                    .value_string("pack", ' ', proof_pack)
                    .value_string("security", ' ', options.ProofSecuritySeed)
                    .value_number("roots", ' ', options.RootOfUnitySecurity, 0, 64)
                        .on_code([&] { if (options.RootOfUnitySecurity.value() == 0) options.RootOfUnityCheck = false; })
                    .check("keep", proof_keep, true)
                    .end()
                .ex_case()
                    .value_string("cert", ' ', proof_cert)
                        .on_check(proof_op, Proof::CERT)
                    .end()
                .end()
            .end()
        .group("-check")
            .exclusive()
                .ex_case().check_code("near", [&] { options.CheckNear = true; options.Check = false; }).end()
                .ex_case().check_code("always", [&] { options.CheckNear = false; options.Check = true; }).end()
                .ex_case().check_code("never", [&] { options.CheckNear = false; options.Check = false; }).end()
                .end()
            .group("strong")
                .check("disable", options.CheckStrong, false)
                .value_number("count", ' ', options.StrongCount, 1, 1048576)
                .value_number("L", ' ', options.StrongL, 1, INT_MAX)
                .value_number("L2", ' ', options.StrongL2, 1, INT_MAX)
                .end()
                //.on_check(options.CheckStrong, true)
            .end()
        .group("-fermat")
            .value_number("a", ' ', options.FermatBase, 2, INT_MAX)
            .end()
            .on_check(options.ForceFermat, true)
        .value_code("-order", ' ', [&](const char* param) { options.OrderA.reset(new InputNum()); return options.OrderA->parse(param, false) && options.OrderA->value() > 1; })
        .group("-divides")
            .exclusive()
                .ex_case()
                    .check("f", options.Divides, "F")
                    .end()
                .ex_case()
                    .check("gf", options.Divides, "GF")
                .optional()
                    .value_number("limit", ' ', options.DividesLimit, 2, 1000000)
                    .end()
                .ex_case()
                    .check("xgf", options.Divides, "xGF")
                .optional()
                    .value_number("limit", ' ', options.DividesLimit, 2, 1000)
                    .end()
                .end()
            .end()
        .group("-factors")
            .list("list", ' ', ',', false)
                .value_code([&](const char* param) {
                        Giant tmp;
                        InputNum input_factor;
                        if (!input_factor.parse(param) || (tmp = input_factor.value()) == 0)
                            return false;
                        if (tmp != 1)
                            input.add_factor(factors.emplace_back(std::move(tmp)));
                        return true;
                    })
                .end()
            .value_code("file", ' ', [&](const char* param) {
                    File factor_file(param, 0);
                    factor_file.read_buffer();
                    if (factor_file.buffer().empty())
                        printf("factor file not found: %s.\n", param);
                    else
                    {
                        std::unique_ptr<TextReader> reader(factor_file.get_textreader());
                        Giant tmp;
                        std::string factor;
                        InputNum input_factor;
                        while (reader->read_textline(factor))
                            if (input_factor.parse(factor) && (tmp = input_factor.value()) != 0 && tmp != 1)
                                input.add_factor(factors.emplace_back(std::move(tmp)));
                    }
                    return true;
                })
            .check("all", options.AllFactors, true)
            .end()
        .group("-time")
            .value_number("write", ' ', Task::DISK_WRITE_TIME, 1, INT_MAX)
            .value_number("progress", ' ', Task::PROGRESS_TIME, 1, INT_MAX)
            .check("coarse", Task::MULS_PER_STATE_UPDATE, Task::MULS_PER_STATE_UPDATE/10)
            .end()
        .group("-support")
            .check("LLR2", supportLLR2, true)
            .end()
        .group("-log")
            .exclusive()
                .ex_case().check("debug", log_level, Logging::LEVEL_DEBUG).end()
                .ex_case().check("info", log_level, Logging::LEVEL_INFO).end()
                .ex_case().check("warning", log_level, Logging::LEVEL_WARNING).end()
                .ex_case().check("error", log_level, Logging::LEVEL_ERROR).end()
                .end()
            .value_string("file", ' ', log_file)
            .check("prime", log_prime, true)
            .end()
        .check("-d", log_level, Logging::LEVEL_INFO)
        .check_code("-test", [&] { exit(testing_main(argc, argv)); })
        .check_code("-batch", [&] { exit(batch_main(argc, argv)); })
#ifdef BOINC
        .check_code("-boinc", [&] { exit(boinc_main(argc, argv)); })
#endif
#ifdef NETPRST
        .check_code("-net", [&] { exit(net_main(argc, argv)); })
#endif
        .check_code("-v", [&] {
                print_banner(options.Arithmetic);
                exit(PRST_EXIT_NORMAL);
            })
        .value_code("-ini", ' ', [&](const char* param) {
                File ini_file(param, 0);
                ini_file.read_buffer();
                if (ini_file.buffer().empty())
                    printf("ini file not found: %s.\n", param);
                else
                    cnfg.parse_ini(ini_file);
                return true;
            })
        .check("-i", show_info, true)
        .check("-info", show_info, true)
        .check("-trial", trial_division, true)
        .value_code("-q", 0, [&](const char* param) {
                if (param[0] != '\"' && !isdigit(param[0]))
                    return false;
                InputNum tmp;
                if (!tmp.parse(param))
                    return false;
                if (show_info)
                    input.print_info();
                input = std::move(tmp);
                for (auto& f : factors)
                    input.add_factor(f);
                return true;
            })
        .default_code([&](const char* param) {
                InputNum tmp;
                InputNum::ParseResult res = tmp.parse(param);
                if (!res)
                    printf("Error parsing %s, pos %d: %s.\n", param, res.pos + 1, res.message.data());
                else
                {
                    if (show_info)
                        input.print_info();
                    input = std::move(tmp);
                    for (auto& f : factors)
                        input.add_factor(f);
                }
            })
        .parse_args(argc, argv);

    if (argc == 1)
    {
        printf("Usage: PRST \"<number>\" <mode> <options>\n");
        printf("Number: [K*]B^N[/D]+C\n\tN![A]+C\n\t[p]N#+C\n\tX\n\tPhi(3,[-]<number>)\n\t(<number>)/F\n");
        printf("Mode: default is primality testing\n");
        printf("\t-v\n");
        printf("\t-info\n");
        printf("\t-test\n");
        printf("\t-batch\n");
        printf("\t-order {<a> | \"<number>\"}\n");
        printf("\t-divides {f | gf | xgf} [limit 12]\n");
        printf("Options:\n");
        printf("\t-ini <filename>\n");
        printf("\t-log [{debug | info | warning | error}] [prime] [file <filename>]\n");
        printf("\t-time [write <sec>] [progress <sec>] [coarse]\n");
        printf("\t-t <threads>\n");
        printf("\t-spin <threads>\n");
        printf("\t-fft+1\n");
        printf("\t-fft [+<inc>] [safety <margin>] [generic] [info]\n");
        printf("\t-cpu {SSE2 | AVX | FMA3 | AVX512F}\n");
        printf("\t-trial\n");
        printf("\t-fermat [a <a>]\n");
        printf("\t-factors [list <factor>,...] [file <filename>] [all]\n");
        printf("\t-check [{near | always| never}] [strong [disable] [count <count>] [L <L>]]\n");
        printf("\t-proof save <count> [name <proof> <product>] [pack <name>] [keep]\n");
        printf("\t-proof build <count> [security <seed>] [roots <depth>] [name <proof> <product>] [pack <name>] [cert <name>] [keep]\n");
        printf("\t-proof cert {<name> | default}\n");
        return PRST_EXIT_NORMAL;
    }

    Arithmetic* arithmetic = Arithmetic::get(options.Arithmetic);
    if (arithmetic == nullptr)
    {
        Arithmetic::print_arithmetics();
        return PRST_EXIT_FAILURE;
    }
    options.test(arithmetic);

    if (input.empty())
    {
        printf("No input.\n");
        return PRST_EXIT_FAILURE;
    }
    if (show_info)
        input.print_info();
    if (show_info && !options.information_only)
        return PRST_EXIT_NORMAL;

    Logging logging(options.information_only && log_level > Logging::LEVEL_INFO ? Logging::LEVEL_INFO : log_level);
    if (!log_file.empty())
        logging.file_log(log_file);
    if (!log_prime)
        logging.file_prime("");

    if (input.bitlen() <= 40)
    {
        logging.info("Trial division test of %s.\n", input.display_text().data());
        auto factors = input.factorize_small();
        RUNASSERT(!factors.empty());
        if (factors[0] == input.value() || (factors[0] == 0 && factors.size() == 1))
        {
            Run::result_prime(input, logging, 0);
            return PRST_EXIT_PRIMEFOUND;
        }
        else
        {
            Run::result_not_prime(input, logging, 0);
            return PRST_EXIT_NORMAL;
        }
    }
    else if (trial_division)
    {
        logging.progress().time_init(0);
        auto factors = input.factorize_small();
        logging.progress().update(1, 0);
        if (!factors.empty())
        {
            Giant factor;
            factor = factors[0];
            Run::result_not_prime_divisible(input, logging, factor, logging.progress().time_total());
            return PRST_EXIT_NORMAL;
        }
    }

    uint32_t fingerprint = input.fingerprint();
    std::string filename_suffix;
    if (options.OrderA && !options.OrderA->empty() && options.OrderA->value() > 1)
        filename_suffix = ".ord" + std::to_string(options.OrderA->fingerprint());
    else if (!options.Divides.empty())
        filename_suffix = ".div";
    else if (options.FermatBase)
        filename_suffix = "." + std::to_string(options.FermatBase.value());
    else if (proof_op == Proof::CERT)
        filename_suffix = ".cert";
    std::string filename_prefix = "prst_" + std::to_string(fingerprint);
    File file_progress(filename_prefix + filename_suffix + ".param", fingerprint);
    file_progress.hash = false;
    logging.file_progress(&file_progress);

    auto newFile = [&](std::unique_ptr<File>& file, const std::string& filename, uint32_t fingerprint, char type = BaseExp::StateValue::TYPE)
    {
        if (supportLLR2)
            file.reset(new LLR2File(filename, input.fingerprint(), type));
        else
            file.reset(new File(filename, fingerprint));
    };

    std::unique_ptr<File> file_cert;
    newFile(file_cert, !proof_cert.empty() && proof_cert != "default" ? proof_cert : filename_prefix + ".cert", fingerprint, Proof::Certificate::TYPE);
    std::unique_ptr<Proof> proof;
    if (proof_op != Proof::NO_OP)
        proof.reset(new Proof(proof_op, proof_count, input, options, *file_cert, logging));

    std::unique_ptr<Run> run(Run::create(arithmetic, input, options, logging, proof.get()));
    if (!run)
        return PRST_EXIT_FAILURE;
    if (run->finished())
        return PRST_EXIT_NORMAL;
    if (run == proof)
        proof.release();

    std::unique_ptr<File> file_proofpoint;
    std::unique_ptr<File> file_proofproduct;
    if (proof)
    {
        proof->fermat().reset(dynamic_cast<Fermat*>(run.get()));
        if (proof->fermat())
        {
            run.release();
            if (!proof_pack.empty())
            {
                proof->container().reset(new container::FileContainer(proof_pack != "default" ? proof_pack : filename_prefix + ".pack"));
                if (proof->container()->error() != container::container_error::OK && (proof_op == Proof::BUILD || proof->container()->error() != container::container_error::EMPTY))
                    logging.warning("Pack %s is corrupted.\n", proof_pack.data());
            }
            newFile(file_proofpoint, !options.ProofPointFilename.empty() ? options.ProofPointFilename : filename_prefix + ".proof", proof->fingerprint());
            newFile(file_proofproduct, !options.ProofProductFilename.empty() ? options.ProofProductFilename : filename_prefix + ".prod", proof->fingerprint(), Proof::Product::TYPE);
            proof->init_files(file_proofpoint.get(), file_proofproduct.get(), file_cert.get());
            proof->set_keep_points(proof_keep);
            run.reset(proof.release());
        }
        else
        {
            logging.warning("Proofs are not implemented in %s. Use -fermat first.\n", run->name().data());
            proof.reset();
        }
    }

    fingerprint = run->fingerprint();
    RUNASSERT(fingerprint);
    File file_checkpoint(filename_prefix + filename_suffix + ".ckpt", fingerprint);
    File file_recoverypoint(filename_prefix + filename_suffix + ".rcpt", fingerprint);

    options.configure(arithmetic);
    logging.progress().configure(arithmetic);
    std::unique_ptr<ModelState> model_state(arithmetic->create_state());
    try
    {
        input.setup(model_state.get());
    }
    catch (const ArithmeticException& e)
    {
        printf("FFT setup error: %s\n", e.what());
        model_state->done();
        return PRST_EXIT_FAILURE;
    }
    catch (const std::exception& e)
    {
        printf("Setup error: %s\n", e.what());
        model_state->done();
        return PRST_EXIT_FAILURE;
    }
    catch (...)
    {
        printf("Unknown error during FFT setup.\n");
        model_state->done();
        return PRST_EXIT_FAILURE;
    }
    logging.info("Using %s.\n", model_state->description().data());

    bool success = false;
    bool failed = false;
    try
    {
        run->run(model_state.get(), file_checkpoint, file_recoverypoint, logging);
        success = run->success();
        file_progress.clear();
    }
    catch (const TaskAbortException&)
    {
        if (!arithmetic->information_only)
            failed = true;
    }
    catch (const ArithmeticException& e)
    {
        printf("Arithmetic error: %s\n", e.what());
        failed = true;
    }
    catch (const std::exception& e)
    {
        printf("Unexpected error: %s\n", e.what());
        failed = true;
    }

    model_state->done();

    return success ? PRST_EXIT_PRIMEFOUND : failed ? PRST_EXIT_FAILURE : PRST_EXIT_NORMAL;
}

Run* Run::create(Arithmetic* arithmetic, InputNum& input, Options& options, Logging& logging, Proof* proof)
{
    logging.report_param("maxmulbyconst", 1);

    // -order
    if (options.OrderA && !options.OrderA->empty() && options.OrderA->value() > 1)
    {
        if (input.type() != InputNum::KBNC || input.c() != 1 || !input.cofactor().empty())
        {
            logging.error("Order can be computed only for fully factored K*B^N+1 primes.\n");
            return nullptr;
        }
        return new Order(arithmetic, input, options, logging);
    }

    // -divides
    if (!options.Divides.empty())
    {
        if (input.type() != InputNum::KBNC || input.c() != 1 || !input.cofactor().empty())
        {
            logging.error("Fermat divisibility can be tested only for fully factored K*B^N+1 primes.\n");
            return nullptr;
        }
        return new FermatDivisor(input, options, logging);
    }

    // -proof cert
    if (proof != nullptr && proof->op() == Proof::CERT)
        return proof;
    
    // -fermat
    if (options.ForceFermat || input.type() == InputNum::GENERIC || std::abs(input.c()) != 1)
        return new Fermat(Fermat::FERMAT, input, options, logging, proof);

    // Proth
    if (input.type() == InputNum::KBNC && input.c() == 1 && input.b() == 2 && log2(input.gk()) < input.n())
        return new Fermat(Fermat::PROTH, input, options, logging, proof);

    input.expand_factors();
    if (!input.is_half_factored())
    {
        logging.warning("Not enough factors for an available deterministic test.\n");
        return new Fermat(Fermat::AUTO, input, options, logging, proof);
    }

    // Pocklington
    if (input.c() == 1)
    {
        // Simpler version of the test for small number of factors.
        if (input.type() == InputNum::KBNC && input.n() > 10 && input.factors().size() < 10)
            return new Pocklington(input, options, logging, proof);
        return new PocklingtonGeneric(arithmetic, input, options, logging);

    }

    // Morrison (based on Lucas chains, 2 times slower)
    if (input.c() == -1)
    {
        // Simpler version of the test for small number of factors.
        if (input.type() == InputNum::KBNC && input.n() > 10 && input.factors().size() < 10)
            return new Morrison(input, options, logging);
        return new MorrisonGeneric(input, options, logging);

    }

    // Unreachable
    return nullptr;
}

void Run::primality_result(Logging& logging)
{
    if (prime())
        result_prime(input, logging, logging.progress().time_total());
    else if (!_factor.empty())
        result_not_prime_divisible(input, logging, _factor, logging.progress().time_total());
    else if (success() && res64().empty())
        result_probable_prime(input, logging, logging.progress().time_total());
    else if (success() && !res64().empty())
        result_not_prime_but_probable_res64(input, logging, res64(), logging.progress().time_total());
    else if (res64().empty())
        result_not_prime(input, logging, logging.progress().time_total());
    else
        result_not_prime_res64(input, logging, res64(), logging.progress().time_total());
}

void Run::result_prime(InputNum& input, Logging& logging, double time)
{
    logging.report_prime(input);
    logging.result(true, "%s is prime! Time: %.1f s.\n", input.display_text().data(), time);
    logging.result_save(input.input_text() + " is prime! Time: " + std::to_string((int)time) + " s.\n");
}

void Run::result_probable_prime(InputNum& input, Logging& logging, double time)
{
    logging.report_prime(input);
    logging.result(true, "%s is a probable prime. Time: %.1f s.\n", input.display_text().data(), time);
    logging.result_save(input.input_text() + " is a probable prime. Time: " + std::to_string((int)time) + " s.\n");
}

void Run::result_not_prime(InputNum& input, Logging& logging, double time)
{
    logging.result(false, "%s is not prime. Time: %.1f s.\n", input.display_text().data(), time);
    logging.result_save(input.input_text() + " is not prime. Time: " + std::to_string((int)time) + " s.\n");
}

void Run::result_not_prime_divisible(InputNum& input, Logging& logging, Giant& factor, double time)
{
    logging.report_factor(input, factor);
    std::string str = (factor.size() <= 2 ? factor.to_string() : "a factor (see factors.txt)");
    logging.result(false, "%s is not prime, divisible by %s. Time: %.1f s.\n", input.display_text().data(), str.data(), time);
    logging.result_save(input.input_text() + " is not prime, divisible by " + str + ". Time: " + std::to_string((int)time) + " s.\n");
}

void Run::result_not_prime_res64(InputNum& input, Logging& logging, const std::string& res64, double time)
{
    logging.result(false, "%s is not prime. RES64: %s, time: %.1f s.\n", input.display_text().data(), res64.data(), time);
    logging.result_save(input.input_text() + " is not prime. RES64: " + res64 + ", time: " + std::to_string((int)time) + " s.\n");
}

void Run::result_not_prime_but_probable_res64(InputNum& input, Logging& logging, const std::string& res64, double time)
{
    logging.result(false, "%s is not prime, although it's a probable prime. RES64: %s, time: %.1f s.\n", input.display_text().data(), res64.data(), time);
    logging.result_save(input.input_text() + " is not prime, although it's a probable prime. RES64: " + res64 + ", time: " + std::to_string((int)time) + " s.\n");
}

void Run::result_not_probable_prime_res64(InputNum& input, Logging& logging, const std::string& res64, double time)
{
    logging.result(false, "%s is not a probable prime. Have you run Fermat test first? RES64: %s, time: %.1f s.\n", input.display_text().data(), res64.data(), time);
    logging.result_save(input.input_text() + " is not a probable prime. Have you run Fermat test first? RES64: " + res64 + ", time: " + std::to_string((int)time) + " s.\n");
}
