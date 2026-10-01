
#include "App_Class.hpp"
#pragma warning(disable : 4996)
#include <stdio.h>
#include <cstdlib>
#include <conio.h>
#define NOMINMAX
#include <windows.h>
#include <timeapi.h>            // timeBeginPeriod/timeEndPeriod (idozito-granularitas)
#pragma comment(lib, "winmm.lib")
#include <iostream>
#include <sstream>
#include <thread>
#include <array>

#include <implot.h>
#include <imgui.h>
#include <vector>
#include <cmath>    // for sin()
#include <ctime>    // for time()
#include <future>

#include <mutex>
#include <atomic>
#include <memory>
#include <chrono>
#include <fstream>
#include <string>
#include <unordered_map>
#include <algorithm>
#include <limits>
#include <cctype>

#include "kiss_fft.h"
#include "Iir.h"

#define DATA_FILE				"data.bin"		// The name of the file which is storing acquired data.
#define ACQUISITION_DURATION_S	10.0f			// The acquisition duration in seconds.
#define FRAME_LENGTH			1				// The number of samples acquired per get data call.
// A Unicorn belso tesztjele. TRUE eseten az eszkoz nem az elektrodakat meri,
// hanem egy szabalyos, minden csatornan azonos negyszogjelet kuld (~3000 uV) -
// ez az SDK-pelda alapertelmezese volt. Valodi mereshez FALSE kell.
#define TESTSIGNAL_ENABLED		FALSE			// TRUE = tesztjel, FALSE = valodi meres
#define _USE_MATH_DEFINE
#define ALPHA_AVG_BUFFER 512


float FS = 250.0f;                               // futasidoben allitodik a forras szerint (Unicorn/MindRove/CSV)
float DT = 1.0f / FS;

const int fft_sample_size = 2500;                // fix marad (buffer- es tomb-meretek ehhez igazodnak)
float WINDOW_SEC = fft_sample_size * DT;         // FS-fuggo: 250 Hz -> 10 sec, 500 Hz -> 5 sec

// Egyetlen helyen szarmaztat mindent a mintaveteli frekvenciabol.
// A processzalas megkezdese ELOTT kell hivni (adataramlas elott), a GUI szal
// ezeket csak olvassa. A fft_sample_size szandekosan fix (Minimalis strategia).
static void SetSamplingRate(float fs)
{
	FS = fs;
	DT = 1.0f / fs;
	WINDOW_SEC = fft_sample_size * DT;
}

const int f_alpha_low = 8;
const int f_alpha_high = 12;
const int f_alpha_center = 10;
const int filter_with = 2;
const double f_theta_center = 5.5;
const double f_theta_width = 3.0;
const double f_beta_center = 21.5;
const double f_beta_width = 17.0;
const int chanel_count = 8;
const double PI = 3.14159265358979323846;

// EMG (armband) feldolgozas parameterei. Az Iir lib kozep/szelesseg parosban
// dolgozik, ezert a 20-240 Hz-es savbol center = 130, width = 220 lesz. A felso
// elt futasidoben a Nyquist ala huzzuk, mert alacsonyabb mintavetelnel (pl. egy
// 250 Hz-es felvetel visszajatszasakor) a 240 Hz mar ervenytelen lenne.
const double f_emg_low = 20.0;
const double f_emg_high = 240.0;
const double f_emg_notch_width = 4.0;     // halozati notch savszelessege
const float EMG_RMS_SEC = 0.1f;           // ~100 ms-os RMS ablak
const int EMG_MAX_NOTCH = 4;              // 50, 100, 150, 200 Hz

// A munkamenet elejen a szurok beallasi tranziense es a nyers jel indulasi
// ugrasa nagysagrendekkel nagyobb, mint a jel. Ennyi masodpercet hagyunk ki a
// fuggoleges skalazasbol (elo nezet), illetve a nyito nezetbol (review).
static constexpr float SETTLING_SEC = 2.0f;


// Include unicorn header-file.
#include "unicorn.h"
#include "board_shim.h"

// Include unicorn lib.
#pragma comment(lib, "Unicorn.lib")

void HandleError(int errorCode);
void PrintErrorMessage(int errorCode);

enum class Source { UNICORN, MINDROVE, CSV, TEST };

// A ket MindRove eszkoz ugyanazzal a board ID-val jelentkezik be: a
// MINDROVE_WIFI_BOARD = 0 a gyarto doksijaban is "MindRove Wifi/ARB-ARC" neven
// szerepel. Az SDK-bol tehat nem lehet megkulonboztetni oket, ezert a
// felhasznalo valasztja ki az Initialization ablakban.
enum class MindRoveDevice { ARC, ARMBAND };

// A feldolgozas profilja. Az arc es minden tobbi forras alfa/theta/beta
// elemzest kap, az armband EMG-t (savszures + halozati notch + RMS burkolo).
enum class SignalMode { EEG, EMG };

static SignalMode SignalModeFor(Source source, MindRoveDevice mindrove_device)
{
	if (source == Source::MINDROVE && mindrove_device == MindRoveDevice::ARMBAND)
		return SignalMode::EMG;

	return SignalMode::EEG;
}

static const char* MindRoveDeviceName(MindRoveDevice device)
{
	return (device == MindRoveDevice::ARMBAND) ? "armband" : "arc";
}

// Csak kezdoertekek: a forrast es a CSV utvonalat futasidoben az Initialization
// ablakban lehet valasztani (lasd AcquisitionSettings).
const Source DEFAULT_SOURCE = Source::CSV;
const char* DEFAULT_CSV_FILE_PATH = R"(..\Teszt\Peterson\Petedefocus.csv)";
const char* RECORD_DIR = R"(..\Felvetelek)";   // ide kerulnek a Record gombbal rogzitett felvetelek (a Teszt melle)

const int MINDROVE_BOARD_ID = (int)BoardIds::MINDROVE_WIFI_BOARD;
const char* MINDROVE_IP_ADDRESS = "";
const int MINDROVE_IP_PORT = -1;

struct SharedData {
	std::array<std::vector<float>, 8> data;
	std::mutex mtx;
};

struct SharedVector {
	std::vector<double> points;
	std::mutex mtx;
};

struct SharedInt {
	int integer;
	std::mutex mtx;
};

SharedData g_data_raw;
SharedData g_data;
SharedData g_data_theta;
SharedData g_data_beta;
SharedData g_data_emg_filtered;   // armband: savszurt + notch-olt jel
SharedData g_data_emg_rms;        // armband: RMS burkolo
SharedInt g_int;
SharedInt g_disp_iteration;
SharedVector g_points;
SharedVector g_theta_beta_ratio;

// ---------------------------------------------------------------------------
// Akvizicios munkamenet.
//
// Ket kulon flag, mert ket kulon eletciklus:
//   g_app_running  - az egesz program el; a GUI ablak bezarasakor valt hamisra.
//   g_acq_running  - fut-e eppen akvizicio. A GUI szal inditja/allitja, az
//                    akvizicios ciklusok ezt figyelik. Akkor is hamisra valt,
//                    ha a forras magatol ert veget (pl. a CSV vegigert), igy a
//                    GUI-bol latszik, hogy a munkamenet lezarult. Korabban egy
//                    kozos g_running volt, ezert a CSV vegen az egesz program
//                    "leallt" es nem lehetett ujra inditani semmit.
// ---------------------------------------------------------------------------
std::atomic<bool> g_app_running{ true };
std::atomic<bool> g_acq_running{ false };

// Szunet: a munkamenet el, csak nem fogyaszt/termel mintat. A Stop-tol az
// kulonbozteti meg, hogy innen folytathato (Continue), mig a Stop lezarja a
// szalat es utana csak uj munkamenet indithato.
// Csak rogzitett/szintetikus forrasnal ertelmes - lasd SourceSupportsPause().
std::atomic<bool> g_acq_paused{ false };

// Az aktualis munkamenet parameterei. Inditaskor a GUI szal irja, az akvizicios
// szal indulaskor egyszer olvassa; a hibauzenetet visszafele adja at.
struct AcquisitionSettings
{
	std::mutex mtx;
	Source source = DEFAULT_SOURCE;
	std::string csv_path = DEFAULT_CSV_FILE_PATH;
	std::string unicorn_serial;          // az Initialization ablakban valasztott eszkoz
	MindRoveDevice mindrove_device = MindRoveDevice::ARC;
	std::string last_error;
};

AcquisitionSettings g_settings;

// A munkamenet feldolgozasi modja. Az akvizicios ag allitja be az adataramlas
// ELOTT, ugyanugy, mint a SetSamplingRate-et; a GUI szal csak olvassa, ebbol
// dolni el, hogy EEG- vagy EMG-fuleket mutat.
std::atomic<SignalMode> g_signal_mode{ SignalMode::EEG };

void Data_aquisition();   // az akvizicios szal belepesi pontja

static std::thread g_acq_thread;

// Leallitja a fuato munkamenetet es megvarja a szal veget. Akkor is helyes, ha
// az akvizicio mar magatol befejezodott: ilyenkor csak a szalat aratja le.
static void StopAcquisition()
{
	g_acq_running.store(false);
	g_acq_paused.store(false);   // kulonben egy szuneteltetett szal a varakozasban ragadna
	if (g_acq_thread.joinable())
		g_acq_thread.join();
}

static void StartAcquisition(Source source, const std::string& csv_path, const std::string& unicorn_serial,
	MindRoveDevice mindrove_device)
{
	StopAcquisition();   // egy korabbi (esetleg mar befejezodott) munkamenet lezarasa

	{
		std::lock_guard<std::mutex> lock(g_settings.mtx);
		g_settings.mindrove_device = mindrove_device;
		g_settings.source = source;
		g_settings.csv_path = csv_path;
		g_settings.unicorn_serial = unicorn_serial;
		g_settings.last_error.clear();
	}

	g_acq_paused.store(false);
	g_acq_running.store(true);
	g_acq_thread = std::thread(Data_aquisition);
}

static Source CurrentSource()
{
	std::lock_guard<std::mutex> lock(g_settings.mtx);
	return g_settings.source;
}

static std::string CurrentCsvPath()
{
	std::lock_guard<std::mutex> lock(g_settings.mtx);
	return g_settings.csv_path;
}

static std::string CurrentUnicornSerial()
{
	std::lock_guard<std::mutex> lock(g_settings.mtx);
	return g_settings.unicorn_serial;
}

static MindRoveDevice CurrentMindRoveDevice()
{
	std::lock_guard<std::mutex> lock(g_settings.mtx);
	return g_settings.mindrove_device;
}

// A felvetel fejlecebe kerulo eszkoznev. Ebbol tudja a visszajatszas, hogy
// EEG- vagy EMG-modban kell megnyitni a fajlt.
static const char* CurrentDeviceTag()
{
	switch (CurrentSource())
	{
	case Source::MINDROVE: return MindRoveDeviceName(CurrentMindRoveDevice());
	case Source::UNICORN:  return "unicorn";
	case Source::TEST:     return "test";
	case Source::CSV:
	default:               return "csv";
	}
}

// Parositott Unicorn eszkozok listaja. A GUI szalrol hivjuk, a Scan gombra;
// nem folyamatosan, mert a lekerdezes eltarthat egy pillanatig.
static std::vector<std::string> EnumerateUnicornDevices(std::string& error)
{
	std::vector<std::string> serials;
	error.clear();

	uint32_t count = 0;
	int code = UNICORN_GetAvailableDevices(NULL, &count, TRUE);
	if (code != UNICORN_ERROR_SUCCESS)
	{
		error = "UNICORN_GetAvailableDevices failed (code " + std::to_string(code) + ")";
		return serials;
	}

	if (count == 0)
	{
		error = "No paired Unicorn device found.";
		return serials;
	}

	std::unique_ptr<UNICORN_DEVICE_SERIAL[]> devices(new UNICORN_DEVICE_SERIAL[count]);
	code = UNICORN_GetAvailableDevices(devices.get(), &count, TRUE);
	if (code != UNICORN_ERROR_SUCCESS)
	{
		error = "UNICORN_GetAvailableDevices failed (code " + std::to_string(code) + ")";
		return serials;
	}

	for (uint32_t i = 0; i < count; ++i)
	{
		// A sorozatszam nem feltetlenul nullaval lezart, ha kitolti a mezot.
		const char* text = devices[i];
		size_t length = 0;
		while (length < UNICORN_SERIAL_LENGTH_MAX && text[length] != '\0')
			length++;

		serials.push_back(std::string(text, length));
	}

	return serials;
}

static std::string CurrentError()
{
	std::lock_guard<std::mutex> lock(g_settings.mtx);
	return g_settings.last_error;
}

// Az akvizicios szalrol hivando, ha a munkamenet hibaval all le.
static void SetAcquisitionError(const std::string& message)
{
	std::cerr << message << "\n";
	std::lock_guard<std::mutex> lock(g_settings.mtx);
	g_settings.last_error = message;
}

// ---------------------------------------------------------------------------
// Felvetel-visszanezes (review).
//
// Kulon ut az akviziciotol: a fajlt egeszben betoltjuk, egyszer vegigszurjuk,
// es utana mar csak rajzoljuk. Nincs korpuffer es nincs idozites, ezert a
// teljes felvetel egyszerre lathato, szabadon gorgetheto es nagyithato -
// szemben az elo nezettel, ahol csak egy ablaknyi mult letezik.
//
// A Recording a betoltes utan valtozatlan, ezert a GUI-nak eleg a shared_ptr-t
// elvennie a zar alatt; magat az adatot mar zar nelkul olvashatja.
// ---------------------------------------------------------------------------
struct Recording
{
	std::string path;
	float sampling_rate = 250.0f;
	std::array<std::vector<float>, 8> raw;      // csatorna-atlag levonva, mint az elo Raw nezetben
	std::array<std::vector<float>, 8> alpha;
	std::array<std::vector<float>, 8> theta;
	std::array<std::vector<float>, 8> beta;
	std::vector<float> occipital_rms;
	std::vector<double> ratio;
	std::vector<double> alpha_peak_times;   // masodpercben
	size_t skipped_rows = 0;

	// EMG (armband) felvetel. A mod a fajl "# device=" fejlecebol derul ki; EEG
	// felvetelnel ezek a tombok uresek maradnak es az EEG fulek jelennek meg.
	SignalMode mode = SignalMode::EEG;
	std::string device;
	std::array<std::vector<float>, 8> emg_filtered;
	std::array<std::vector<float>, 8> emg_rms;

	size_t SampleCount() const { return raw[0].size(); }
	double DurationSec() const { return sampling_rate > 0.0f ? (double)raw[0].size() / (double)sampling_rate : 0.0; }

	// A nyito nezet a beallasi szakasz utan kezdodik: az elso masodpercekben a
	// szurok tranziense es a nyers jel indulasi ugrasa nagysagrendekkel nagyobb,
	// mint a jel, es teljesen elnyomna a fuggoleges skalat. Balra gorgetve a
	// tranziens tovabbra is megnezheto.
	double ViewStartSec() const
	{
		return (DurationSec() > (double)SETTLING_SEC * 2.0) ? (double)SETTLING_SEC : 0.0;
	}
};

std::mutex g_review_mtx;
std::shared_ptr<const Recording> g_review;
std::string g_review_error;
std::atomic<bool> g_review_loading{ false };

static std::shared_ptr<const Recording> CurrentReview()
{
	std::lock_guard<std::mutex> lock(g_review_mtx);
	return g_review;
}

static std::string CurrentReviewError()
{
	std::lock_guard<std::mutex> lock(g_review_mtx);
	return g_review_error;
}

static void StartReview(const std::string& path);   // implementacio a szurok utan
static void StopReview();

// ---------------------------------------------------------------------------
// Nyers adat rogzitese CSV-be.
// Inditas/leallitas a GUI szalrol (Start/Stop recording), iras az akvizicios
// szalrol mintankent. A formatum megegyezik a Teszt/ alatti felvetelekkel,
// igy a rogzitett fajl a Source::CSV agon visszajatszhato.
// ---------------------------------------------------------------------------
struct Recorder
{
	std::mutex mtx;
	std::ofstream file;
	std::atomic<bool> active{ false };   // gyors kiszallas a mintankenti uton
	std::string path;
	unsigned long long sample_count = 0;
	float sampling_rate = 0.0f;          // 0 = meg nem tudjuk (nem jott minta)
	bool header_written = false;         // a fejlec az elso mintanal keszul
};

struct RecordingStatus
{
	bool active = false;
	std::string path;
	unsigned long long sample_count = 0;
	float sampling_rate = 0.0f;
};

Recorder g_recorder;

static std::string MakeRecordingPath()
{
	const std::time_t now = std::time(nullptr);
	const std::tm* local_time = std::localtime(&now);
	char stamp[32] = {};
	if (local_time != nullptr)
		std::strftime(stamp, sizeof(stamp), "%Y%m%d_%H%M%S", local_time);

	return std::string(RECORD_DIR) + R"(\rec_)" + stamp + ".csv";
}

// A GUI szalrol hivando.
static bool StartRecording()
{
	std::lock_guard<std::mutex> lock(g_recorder.mtx);
	if (g_recorder.file.is_open())
		return true;

	CreateDirectoryA(RECORD_DIR, nullptr);   // ha mar letezik, a hibat szandekosan elnyeljuk

	const std::string path = MakeRecordingPath();
	g_recorder.file.open(path.c_str(), std::ios::out | std::ios::trunc);
	if (!g_recorder.file.is_open())
	{
		std::cerr << "Error creating recording file: " << path << "\n";
		return false;
	}

	g_recorder.path = path;
	g_recorder.sample_count = 0;
	g_recorder.sampling_rate = 0.0f;    // meg nem tudjuk; az elso mintanal derul ki
	g_recorder.header_written = false;

	// A fejlecet szandekosan NEM itt irjuk ki. Az FS-t az akvizicios ag allitja be
	// a munkamenet indulasakor, a Unicorn ag viszont csak azutan, hogy a konzolon
	// kivalasztottad az eszkozt - addig a Record gomb mar aktiv. Ha itt irnank a
	// fejlecet, az elozo munkamenet rataja kerulne bele. Az elso rogzitett minta
	// pillanataban viszont mar biztosan a valodi eszkozrata van ervenyben.

	g_recorder.active.store(true);
	std::cout << "Recording started: " << path << std::endl;
	return true;
}

// A GUI szalrol es a program leallitasakor hivando.
static void StopRecording()
{
	std::lock_guard<std::mutex> lock(g_recorder.mtx);
	if (!g_recorder.file.is_open())
		return;

	g_recorder.active.store(false);
	g_recorder.file.flush();
	g_recorder.file.close();

	// Ha egy minta sem jott (pl. az akvizicio el sem indult), a fajl ures: sem
	// fejlec, sem adat nincs benne. Nem hagyunk maga utan nulla bajtos fajlt.
	if (!g_recorder.header_written)
	{
		std::remove(g_recorder.path.c_str());
		std::cout << "Recording discarded (no samples): " << g_recorder.path << std::endl;
		g_recorder.path.clear();
		return;
	}

	std::cout << "Recording stopped: " << g_recorder.path
		<< " (" << g_recorder.sample_count << " samples @ "
		<< g_recorder.sampling_rate << " Hz)" << std::endl;
}

// Az akvizicios szalrol hivando, mintankent.
static void RecordSample(const std::array<float, 8>& sample)
{
	if (!g_recorder.active.load(std::memory_order_relaxed))
		return;

	std::lock_guard<std::mutex> lock(g_recorder.mtx);
	if (!g_recorder.file.is_open())   // a GUI kozben leallithatta
		return;

	// A fejlec az elso mintanal keszul el: ekkor mar fut az akvizicio, tehat az FS
	// a valodi eszkozrata (Unicorn 250, MindRove tipikusan 500). Mindket sort
	// kihagyja a TryParseCsvRow visszajatszaskor, mert nem parse-olhato szam.
	if (!g_recorder.header_written)
	{
		const char* device = CurrentDeviceTag();

		g_recorder.sampling_rate = FS;
		g_recorder.file << "# fs=" << FS << "\n";
		g_recorder.file << "# device=" << device << "\n";
		g_recorder.file << "EEG 1, EEG 2, EEG 3, EEG 4, EEG 5, EEG 6, EEG 7, EEG 8\n";
		g_recorder.header_written = true;
		std::cout << "Recording rate: " << FS << " Hz, device: " << device << std::endl;
	}

	char line[512];
	const int length = snprintf(line, sizeof(line),
		"%.3f, %.3f, %.3f, %.3f, %.3f, %.3f, %.3f, %.3f\n",
		sample[0], sample[1], sample[2], sample[3],
		sample[4], sample[5], sample[6], sample[7]);

	if (length > 0 && length < (int)sizeof(line))
		g_recorder.file.write(line, length);

	g_recorder.sample_count++;
	if ((g_recorder.sample_count % 250) == 0)   // kb. masodpercenkent, osszeomlas ellen
		g_recorder.file.flush();
}

static RecordingStatus GetRecordingStatus()
{
	RecordingStatus status;
	std::lock_guard<std::mutex> lock(g_recorder.mtx);
	status.active = g_recorder.file.is_open();
	status.path = g_recorder.path;
	status.sample_count = g_recorder.sample_count;
	status.sampling_rate = g_recorder.sampling_rate;
	return status;
}

// Csak a fajlnev; a teljes utvonal nem ferne el a fo ablak felso soraban.
static std::string RecordingFileName(const std::string& path)
{
	return path.substr(path.find_last_of("\\/") + 1);
}

// Elo eszkoznel nincs szunet: az eszkoz folyamatosan kuld, a megallitott
// feldolgozas csak eldobott mintakat vagy felgyulo eszkozpuffert jelentene.
// Csak a rogzitett (CSV) es a szintetikus (TEST) forras szuneteltetheto.
static bool SourceSupportsPause(Source source)
{
	return source == Source::CSV || source == Source::TEST;
}

static constexpr float PLOT_HEIGHT = 200.0f;
static constexpr ImVec4 SIGNAL_LINE_COLOR = ImVec4(0.0f, 1.0f, 1.0f, 1.0f);
static constexpr float SIGNAL_LINE_WEIGHT = 2.5f;
static constexpr ImPlotFlags PLOT_FLAGS = ImPlotFlags_NoInputs | ImPlotFlags_NoMenus;
static constexpr ImPlotAxisFlags PLOT_AXIS_FLAGS = ImPlotAxisFlags_AutoFit;

static bool HasDisplayWindowChanged(const char* window_title, int display_iteration)
{
	static std::unordered_map<std::string, int> last_iterations;
	int& last_iteration = last_iterations[window_title];
	const bool changed = last_iteration != display_iteration;
	last_iteration = display_iteration;
	return changed;
}

static void SetupNextPlotView(bool display_window_changed)
{
	if (display_window_changed)
	{
		ImPlot::SetNextAxesToFit();
	}
}

// ---------------------------------------------------------------------------
// Beallasi szakasz es tengelyrogzites.
//
// Egy munkamenet elejen a puffer elejere a szurok beallasi tranziense es a nyers
// jel indulasi ugrasa kerul (a teszt-CSV elso soraiban pl. 100 000 uV korul).
// Az auto-fit erre all ra, es a valodi jel lapos vonalla zsugorodik. A tranziens
// az elso ablak vegeig bent marad a korpufferben, ezert nem eleg a beallasi
// masodpercre vedekezni: az ELSO ablakban rogzitjuk a tengelyt, meghozza a
// beallasi szakaszon TULI mintak tartomanyahoz. A masodik ablaktol a tranziens
// mar felul lett irva, ott mehet a szokasos auto-fit.
// ---------------------------------------------------------------------------
static int SettlingSampleCount()
{
	return std::min((int)(FS * SETTLING_SEC), fft_sample_size / 2);
}

template <typename T>
static bool ComputeSettledRange(const std::vector<T>& data, int write_index, double& out_min, double& out_max)
{
	const int begin = SettlingSampleCount();
	const int end = std::min((int)data.size(), write_index);
	if (end - begin < 2)
		return false;

	// A varrat-kihagyas NaN-okat tesz a tombbe; azokat at kell lepni, kulonben
	// a min/max NaN-na valna es a tengely hasznalhatatlan lenne.
	bool any = false;
	T lo = 0;
	T hi = 0;
	for (int i = begin; i < end; ++i)
	{
		if (!std::isfinite((double)data[i]))
			continue;

		if (!any)
		{
			lo = data[i];
			hi = data[i];
			any = true;
			continue;
		}

		lo = std::min(lo, data[i]);
		hi = std::max(hi, data[i]);
	}

	if (!any || !(hi > lo))
		return false;

	const double margin = (double)(hi - lo) * 0.1;
	out_min = (double)lo - margin;
	out_max = (double)hi + margin;
	return true;
}

// A fuggoleges tengelyt az elso ablakban rogziti, kesobb auto-fit-et hasznal.
// BeginPlot utan, a rajzolas elott hivando. Igazzal ter vissza, ha rogzitett.
template <typename T>
static bool SetupSignalAxes(const char* x_label, const char* y_label,
	const std::vector<T>& data, int display_iteration, int write_index)
{
	double lo = 0.0;
	double hi = 0.0;
	const bool fixed_y = (display_iteration == 0) && ComputeSettledRange(data, write_index, lo, hi);

	ImPlot::SetupAxes(x_label, y_label, PLOT_AXIS_FLAGS,
		fixed_y ? ImPlotAxisFlags_None : PLOT_AXIS_FLAGS);

	if (fixed_y)
		ImPlot::SetupAxisLimits(ImAxis_Y1, lo, hi, ImPlotCond_Always);

	return fixed_y;
}

// Piros fuggoleges vonal: a korpufferben eppen ott tart a kiiras.
// BeginPlot/EndPlot kozott hivando.
static void PlotWriteCursor(int write_index, int display_iteration)
{
	double xs[] = { ((double)write_index / FS) + (double)display_iteration * WINDOW_SEC };
	ImPlot::SetNextLineStyle(ImVec4(1, 0, 0, 1), 4.0f);
	ImPlot::PlotInfLines("current space", xs, 1, ImPlotItemFlags_NoLegend, true);
}

// CH6-CH8 atlagabol csuszoablakos RMS, gorgo osszeggel: O(N) a korabbi
// O(N * ablak) helyett. Az elo nezet ezt kepkockankent szamolta ujra, review
// modban pedig egy hosszu felvetelen a regi valtozat hasznalhatatlan lenne.
static void ComputeOccipitalRms(const std::array<std::vector<float>, 8>& alpha,
	int rms_window, std::vector<float>& out_rms)
{
	const int size = (int)alpha[5].size();
	out_rms.assign(size, 0.0f);
	if (size <= 0 || rms_window <= 0)
		return;

	double sumsq = 0.0;
	for (int i = 0; i < size; ++i)
	{
		const float mean = (alpha[5][i] + alpha[6][i] + alpha[7][i]) / 3.0f;
		sumsq += (double)mean * (double)mean;

		const int begin = std::max(0, i - rms_window + 1);
		if (i - rms_window >= 0)
		{
			const float old_mean = (alpha[5][i - rms_window] + alpha[6][i - rms_window] + alpha[7][i - rms_window]) / 3.0f;
			sumsq -= (double)old_mean * (double)old_mean;
		}

		const int count = i - begin + 1;
		out_rms[i] = (count > 0) ? (float)std::sqrt(sumsq / count) : 0.0f;
	}
}

static void RemoveChannelMean(std::array<std::vector<float>, 8>& data)
{
	for (int ch = 0; ch < 8; ++ch)
	{
		if (data[ch].empty())
			continue;

		double sum = 0.0;
		for (float sample : data[ch])
			sum += sample;

		const float mean = static_cast<float>(sum / data[ch].size());
		for (float& sample : data[ch])
			sample -= mean;
	}
}

// Lassu alapvonal levonasa csuszoablakos (kozepre igazitott) atlaggal.
//
// A RemoveChannelMean csak egy konstanst von le, igy a masodperces nagysagrendu
// elektroda-drift bentmarad. Szaraz EMG-elektrodanal ez tobb ezer uV is lehet,
// es a fuggoleges auto-skalazas rea all: a tenyleges jel lapos savva zsugorodik.
// Ez gyakorlatilag egy enyhe felulatereszto; az ablakhossz szabja meg, hol van a
// vagasi frekvencia (~0.44/ablakhossz).
static void RemoveSlowBaseline(std::array<std::vector<float>, 8>& data, int window)
{
	if (window < 3)
		return;

	const int half = window / 2;

	for (int ch = 0; ch < 8; ++ch)
	{
		std::vector<float>& channel = data[ch];
		const int n = (int)channel.size();
		if (n < window)
			continue;

		std::vector<float> baseline(n, 0.0f);

		// Gorgo osszeg, hogy az egesz O(N) legyen es ne O(N * ablak).
		double sum = 0.0;
		int count = 0;
		for (int i = 0; i <= std::min(half, n - 1); ++i)
		{
			sum += channel[i];
			count++;
		}

		for (int i = 0; i < n; ++i)
		{
			baseline[i] = (count > 0) ? (float)(sum / count) : 0.0f;

			const int add = i + half + 1;
			const int remove = i - half;
			if (add < n)
			{
				sum += channel[add];
				count++;
			}
			if (remove >= 0)
			{
				sum -= channel[remove];
				count--;
			}
		}

		for (int i = 0; i < n; ++i)
			channel[i] -= baseline[i];
	}
}

// A write-kurzor korul kihagyunk egy szakaszt a rajzolasbol.
//
// Ket oka van. Egyreszt a korpufferben a kurzortol jobbra meg az elozo
// korbefordulas adata all, ami egy teljes ablaknyival (5-10 s) regebbi: a ket
// szakasz osszeer, es a varratnal latszolagos ugras jelenik meg. Masreszt a
// RemoveSlowBaseline ablaka atlog a varraton, es ket tavoli idopontot atlagol
// ossze - az igy kapott hibas alapvonal nagy tuskekent jelenne meg. Ezert a
// kitakaras a varrat KORUL szimmetrikus, es legalabb akkora, mint az alapvonal
// ablakanak a fele. A NaN-okat az ImPlot a SkipNaN hatasara kihagyja.
static void BlankWriteSeam(std::array<std::vector<float>, 8>& data, int write_index, int half_width)
{
	const int half = std::max(2, half_width);

	for (int ch = 0; ch < 8; ++ch)
	{
		const int n = (int)data[ch].size();
		if (n <= 2 * half + 1)
			continue;

		for (int k = -half; k <= half; ++k)
			data[ch][((write_index + k) % n + n) % n] = std::numeric_limits<float>::quiet_NaN();
	}
}

static constexpr int CHANNEL_GRID_ROWS = 4;
static constexpr int CHANNEL_GRID_COLS = 2;
static constexpr ImPlotSubplotFlags CHANNEL_GRID_FLAGS =
	ImPlotSubplotFlags_LinkAllX | ImPlotSubplotFlags_NoMenus;

static const char* SourceName(Source source)
{
	switch (source)
	{
	case Source::UNICORN:  return "Unicorn";
	case Source::MINDROVE: return "MindRove";
	case Source::CSV:      return "CSV";
	case Source::TEST:     return "Test signal";
	default:               return "?";
	}
}

// ---------------------------------------------------------------------------
// Media-gombok. Az ImGui alap fontja (ProggyClean) csak ASCII, a Unicode media
// jelek (U+25B6 stb.) nem lennenek benne, ezert az ikonokat magunk rajzoljuk az
// ImDrawList primitivjeivel. Igy nem fuggunk rendszerfonttol es DPI-n is eles.
// ---------------------------------------------------------------------------
enum class MediaIcon { Play, Pause, Stop, Record, RecordStop };

static constexpr float MEDIA_BUTTON_SIZE = 30.0f;

static bool MediaButton(const char* id, MediaIcon icon, bool enabled, const char* tooltip)
{
	const ImVec2 size(MEDIA_BUTTON_SIZE, MEDIA_BUTTON_SIZE);
	const ImVec2 origin = ImGui::GetCursorScreenPos();

	if (!enabled)
		ImGui::BeginDisabled();

	const bool pressed = ImGui::InvisibleButton(id, size);
	const bool hovered = ImGui::IsItemHovered();
	const bool held = ImGui::IsItemActive();
	// Tiltott gombnal is jarjon a tooltip: ott a legfontosabb megmondani, miert tiltott.
	const bool hovered_for_tip = ImGui::IsItemHovered(ImGuiHoveredFlags_AllowWhenDisabled);

	ImDrawList* draw = ImGui::GetWindowDrawList();
	const ImU32 frame = ImGui::GetColorU32(held ? ImGuiCol_ButtonActive
		: hovered ? ImGuiCol_ButtonHovered : ImGuiCol_Button);
	draw->AddRectFilled(origin, ImVec2(origin.x + size.x, origin.y + size.y), frame, 4.0f);

	const float cx = origin.x + size.x * 0.5f;
	const float cy = origin.y + size.y * 0.5f;
	const float r = size.x * 0.25f;

	const ImU32 mark = enabled ? IM_COL32(236, 236, 236, 255) : IM_COL32(110, 115, 125, 255);
	const ImU32 red = enabled ? IM_COL32(232, 62, 62, 255) : IM_COL32(120, 70, 70, 255);

	switch (icon)
	{
	case MediaIcon::Play:
		draw->AddTriangleFilled(ImVec2(cx - r * 0.65f, cy - r),
			ImVec2(cx + r, cy),
			ImVec2(cx - r * 0.65f, cy + r), mark);
		break;
	case MediaIcon::Pause:
		draw->AddRectFilled(ImVec2(cx - r * 0.8f, cy - r), ImVec2(cx - r * 0.2f, cy + r), mark);
		draw->AddRectFilled(ImVec2(cx + r * 0.2f, cy - r), ImVec2(cx + r * 0.8f, cy + r), mark);
		break;
	case MediaIcon::Stop:
		draw->AddRectFilled(ImVec2(cx - r * 0.85f, cy - r * 0.85f),
			ImVec2(cx + r * 0.85f, cy + r * 0.85f), mark);
		break;
	case MediaIcon::Record:
		draw->AddCircleFilled(ImVec2(cx, cy), r, red, 28);
		break;
	case MediaIcon::RecordStop:
		draw->AddRectFilled(ImVec2(cx - r * 0.85f, cy - r * 0.85f),
			ImVec2(cx + r * 0.85f, cy + r * 0.85f), red);
		break;
	}

	if (!enabled)
		ImGui::EndDisabled();

	if (hovered_for_tip && tooltip != nullptr)
		ImGui::SetTooltip("%s", tooltip);

	return pressed;
}

// Egy sav 8 csatornaja egyseges racsban, kozos idotengellyel.
static void DrawChannelGrid(const char* grid_id, SharedData& source, const char* y_label,
	bool remove_mean, bool with_alpha_peaks)
{
	std::array<std::vector<float>, 8> local_data;
	int local_index = 0;
	int iteration = 0;

	{
		std::lock_guard<std::mutex> data_lock(source.mtx);
		for (int i = 0; i < 8; ++i)
			local_data[i] = source.data[i];
	}
	{
		std::lock_guard<std::mutex> int_lock(g_int.mtx);
		local_index = g_int.integer;
	}
	{
		std::lock_guard<std::mutex> disp_lock(g_disp_iteration.mtx);
		iteration = g_disp_iteration.integer;
	}

	// A varrat korul ennyit takarunk ki. Alapvonal-levonas eseten legalabb az
	// ablak felet, kulonben a szuro varratnal keletkezo hibaja latszana.
	int seam_half = std::max(4, fft_sample_size / 100);

	if (remove_mean)
	{
		// EMG-nel a konstans atlag keves: a szaraz elektroda driftje tobb ezer uV
		// is lehet, es elnyomja a jelet. Ott lassu alapvonalat vonunk le (~0.2 s,
		// azaz kb. 2 Hz-es felulatereszto), ami a 20-240 Hz-es EMG-savbol semmit
		// nem visz el. EEG-ben marad a konstans atlag, hogy a delta/theta savot
		// ne csorbitsuk es az eddigi kep valtozatlan legyen.
		if (g_signal_mode.load() == SignalMode::EMG)
		{
			const int baseline_window = std::max(3, (int)(0.2f * FS));
			RemoveSlowBaseline(local_data, baseline_window);
			seam_half = std::max(seam_half, baseline_window / 2 + 4);
		}
		else
		{
			RemoveChannelMean(local_data);
		}
	}

	BlankWriteSeam(local_data, local_index, seam_half);

	std::vector<int> peak_indices;
	std::vector<float> peak_times;
	if (with_alpha_peaks)
	{
		{
			std::lock_guard<std::mutex> points_lock(g_points.mtx);
			peak_indices.reserve(g_points.points.size());
			for (double p : g_points.points)
				peak_indices.push_back(static_cast<int>(p));
		}

		peak_times.resize(peak_indices.size());
		for (size_t k = 0; k < peak_indices.size(); ++k)
			peak_times[k] = static_cast<float>(peak_indices[k] * DT + WINDOW_SEC * iteration);
	}

	const bool display_window_changed = HasDisplayWindowChanged(grid_id, iteration);

	if (ImPlot::BeginSubplots(grid_id, CHANNEL_GRID_ROWS, CHANNEL_GRID_COLS, ImVec2(-1, -1), CHANNEL_GRID_FLAGS))
	{
		for (int ch = 0; ch < 8; ++ch)
		{
			const std::string plot_title = "Ch" + std::to_string(ch + 1);

			SetupNextPlotView(display_window_changed);
			if (ImPlot::BeginPlot(plot_title.c_str(), ImVec2(), PLOT_FLAGS))
			{
				SetupSignalAxes("sec", y_label, local_data[ch], iteration, local_index);
				ImPlot::SetNextLineStyle(SIGNAL_LINE_COLOR, SIGNAL_LINE_WEIGHT);
				ImPlot::PlotLine(plot_title.c_str(), local_data[ch].data(), (int)local_data[ch].size(),
					// SkipNaN NELKUL: az ImPlot alapbol hianyzo adatkent, azaz
					// szakadaskent rajzolja a NaN-t - pont ezt akarjuk a varratnal.
					// A SkipNaN epp az ellenkezoje: atugrana rajtuk es osszekotne.
					DT, WINDOW_SEC * iteration, ImPlotItemFlags_NoLegend);

				PlotWriteCursor(local_index, iteration);

				if (with_alpha_peaks && !peak_times.empty())
				{
					std::vector<float> point_positions;
					point_positions.reserve(peak_indices.size());
					for (int idx : peak_indices)
					{
						if (idx >= 0 && idx < (int)local_data[ch].size())
							point_positions.push_back(local_data[ch][idx]);
					}

					if (peak_times.size() == point_positions.size())
						ImPlot::PlotScatter("detected alpha waves", peak_times.data(),
							point_positions.data(), (int)point_positions.size());
				}

				ImPlot::EndPlot();
			}
		}

		ImPlot::EndSubplots();
	}
}

// Occipitalis alpha RMS (CH6-CH7-CH8 atlaga).
static void DrawOccipitalAlpha()
{
	std::array<std::vector<float>, 8> local_data;
	int local_index = 0;
	int iteration = 0;
	{
		std::lock_guard<std::mutex> lock(g_data.mtx);
		for (int i = 0; i < 8; i++)
			local_data[i] = g_data.data[i];
	}
	{
		std::lock_guard<std::mutex> int_lock(g_int.mtx);
		local_index = g_int.integer;
	}
	{
		std::lock_guard<std::mutex> disp_lock(g_disp_iteration.mtx);
		iteration = g_disp_iteration.integer;
	}

	// 1 masodperces RMS ablak a forras sajat mintaveteleval. Eddig fixen 250 minta
	// volt, ami 500 Hz-en (MindRove) fel masodpercet jelentett, holott a szandek
	// - a komment szerint is - egy masodperc volt. Ugyanazt a kozos, gorgo
	// osszeges valtozatot hasznaljuk, mint a review ag.
	static std::vector<float> occ_alpha_rms;
	ComputeOccipitalRms(local_data, (int)FS, occ_alpha_rms);

	// TODO(arc): csatornakiosztas ellenorzese. A CH6-8 = occipitalis felteves a
	// Unicornra igaz; az arc csatornasorrendjerol sem az SDK, sem a gyarto
	// publikus doksija nem ad informaciot (kozos board ID az armbanddel).
	if (CurrentSource() == Source::MINDROVE && CurrentMindRoveDevice() == MindRoveDevice::ARC)
	{
		ImGui::TextColored(ImVec4(1.0f, 0.75f, 0.3f, 1.0f),
			"arc: nincs occipitalis elektroda, a CH6-8 nem occipitalis");
	}

	SetupNextPlotView(HasDisplayWindowChanged("##occ_alpha_tab", iteration));
	if (ImPlot::BeginPlot("Occipital Alpha RMS (CH6-CH7-CH8)", ImVec2(-1, -1), PLOT_FLAGS))
	{
		SetupSignalAxes("sec", "uV", occ_alpha_rms, iteration, local_index);
		ImPlot::SetNextLineStyle(SIGNAL_LINE_COLOR, SIGNAL_LINE_WEIGHT);
		ImPlot::PlotLine("Occ Alpha RMS", occ_alpha_rms.data(), (int)occ_alpha_rms.size(),
			DT, WINDOW_SEC * iteration, ImPlotItemFlags_NoLegend);
		PlotWriteCursor(local_index, iteration);
		ImPlot::EndPlot();
	}
}

// Armband: csatornankenti pillanatnyi RMS oszlopdiagramon. Okolszoritasnal az
// erintett csatornak lathatoan kilengenek, lazitasra visszaesnek.
static void DrawEmgActivation()
{
	std::array<float, 8> level{};
	int local_index = 0;

	{
		std::lock_guard<std::mutex> int_lock(g_int.mtx);
		local_index = g_int.integer;
	}
	{
		std::lock_guard<std::mutex> lock(g_data_emg_rms.mtx);
		for (int ch = 0; ch < 8; ++ch)
		{
			const std::vector<float>& channel = g_data_emg_rms.data[ch];
			if (!channel.empty())
			{
				// A write-kurzor elotti minta a legfrissebb lezart ertek.
				const int index = (local_index > 0) ? (local_index - 1) : ((int)channel.size() - 1);
				level[ch] = channel[index];
			}
		}
	}

	static const char* const kChannelLabels[] = { "Ch1", "Ch2", "Ch3", "Ch4", "Ch5", "Ch6", "Ch7", "Ch8" };
	static const double kPositions[] = { 0, 1, 2, 3, 4, 5, 6, 7 };

	if (ImPlot::BeginPlot("EMG activation (RMS per channel)", ImVec2(-1, -1), PLOT_FLAGS))
	{
		ImPlot::SetupAxes("channel", "microV RMS", ImPlotAxisFlags_None, ImPlotAxisFlags_AutoFit);
		ImPlot::SetupAxisTicks(ImAxis_X1, kPositions, 8, kChannelLabels);
		ImPlot::SetupAxisLimits(ImAxis_X1, -0.5, 7.5, ImPlotCond_Always);
		ImPlot::PlotBars("RMS", level.data(), 8, 0.6, 0.0, ImPlotItemFlags_NoLegend);
		ImPlot::EndPlot();
	}
}

// Theta/beta teljesitmenyarany (CH1, CH3, CH5).
static void DrawThetaBetaRatio()
{
	std::vector<double> local_ratio;
	int local_index = 0;
	int iteration = 0;
	{
		std::lock_guard<std::mutex> ratio_lock(g_theta_beta_ratio.mtx);
		local_ratio = g_theta_beta_ratio.points;
	}
	{
		std::lock_guard<std::mutex> int_lock(g_int.mtx);
		local_index = g_int.integer;
	}
	{
		std::lock_guard<std::mutex> disp_lock(g_disp_iteration.mtx);
		iteration = g_disp_iteration.integer;
	}

	SetupNextPlotView(HasDisplayWindowChanged("##theta_beta_tab", iteration));
	if (ImPlot::BeginPlot("Theta/Beta Power Ratio (CH1, CH3, CH5)", ImVec2(-1, -1), PLOT_FLAGS))
	{
		SetupSignalAxes("sec", "theta/beta", local_ratio, iteration, local_index);
		ImPlot::SetNextLineStyle(SIGNAL_LINE_COLOR, SIGNAL_LINE_WEIGHT);
		ImPlot::PlotLine("Theta/Beta", local_ratio.data(), (int)local_ratio.size(),
			DT, WINDOW_SEC * iteration, ImPlotItemFlags_NoLegend);
		PlotWriteCursor(local_index, iteration);
		ImPlot::EndPlot();
	}
}

// A rogzites sajat kis kerete, a fo ablak folott.
// ---------------------------------------------------------------------------
// Review nezet.
//
// Ket dologban ter el az elo nezettol: az egesz felvetel lathato (nem csak egy
// ablaknyi), es a pan/zoom engedelyezett (nincs ImPlotFlags_NoInputs). Az X
// tengelyt nem auto-fit-eljuk, mert az minden kepkockan elvenne a kezi nezetet;
// az Y-t igen, igy nagyitaskor a fuggoleges skala a lathato reszhez igazodik.
// ---------------------------------------------------------------------------
static constexpr ImPlotFlags REVIEW_PLOT_FLAGS = ImPlotFlags_NoMenus;

// A LinkAllX csak egy subplot-racson belul kot ossze; itt minden review plot a
// SetupAxisLinks-en keresztul ugyanarra a ket valtozora hivatkozik, igy az
// idotartomany a fulek kozott is kozos marad (a Raw fulon beallitott nagyitas
// az Alpha fulon is ervenyes). A ketto egyutt osszeakadna, ezert a LinkAllX-et
// itt nem hasznaljuk.
static constexpr ImPlotSubplotFlags REVIEW_GRID_FLAGS = ImPlotSubplotFlags_NoMenus;
static constexpr int REVIEW_MAX_POINTS = 4000;   // nagysagrendileg a plot szelessege pixelben
static constexpr int REVIEW_MAX_MARKERS = 3000;  // ennel tobb csucsjeloles amugy is olvashatatlan

// Csak a lathato tartomanyt rajzolja, es ha az tul suru, ritkitva. Enelkul egy
// oras felvetelnel kepkockankent tobb millio pontot iteralnank vegig. A ritkitas
// kizoomolva elrejthet egy-egy tuskét - ranagyitva a teljes felbontas latszik.
template <typename T>
static void PlotVisibleRange(const char* label, const std::vector<T>& data, double dt)
{
	if (data.size() < 2)
		return;

	const ImPlotRect limits = ImPlot::GetPlotLimits();
	const int count = (int)data.size();

	int begin = (int)std::floor(limits.X.Min / dt) - 1;
	int end = (int)std::ceil(limits.X.Max / dt) + 2;
	begin = std::max(0, std::min(begin, count));
	end = std::max(begin, std::min(end, count));

	const int visible = end - begin;
	if (visible < 2)
		return;

	const int stride = std::max(1, visible / REVIEW_MAX_POINTS);
	ImPlot::PlotLine(label, data.data() + begin, visible / stride,
		dt * stride, (double)begin * dt, ImPlotItemFlags_NoLegend,
		0, (int)(stride * sizeof(T)));
}

static void DrawReviewChannelGrid(const char* grid_id, const Recording& rec,
	const std::array<std::vector<float>, 8>& data, const char* y_label,
	bool show_alpha_peaks, double* x_min, double* x_max)
{
	const double dt = 1.0 / (double)rec.sampling_rate;

	if (ImPlot::BeginSubplots(grid_id, CHANNEL_GRID_ROWS, CHANNEL_GRID_COLS, ImVec2(-1, -1), REVIEW_GRID_FLAGS))
	{
		for (int ch = 0; ch < 8; ++ch)
		{
			const std::string plot_title = "Ch" + std::to_string(ch + 1);

			if (ImPlot::BeginPlot(plot_title.c_str(), ImVec2(), REVIEW_PLOT_FLAGS))
			{
				ImPlot::SetupAxes("sec", y_label, ImPlotAxisFlags_None, ImPlotAxisFlags_AutoFit);
				// Az ImPlot innen olvassa a tartomanyt, es a felhasznalo
				// gorgetese/nagyitasa utan ide is irja vissza.
				ImPlot::SetupAxisLinks(ImAxis_X1, x_min, x_max);

				ImPlot::SetNextLineStyle(SIGNAL_LINE_COLOR, SIGNAL_LINE_WEIGHT);
				PlotVisibleRange(plot_title.c_str(), data[ch], dt);

				if (show_alpha_peaks && !rec.alpha_peak_times.empty())
				{
					const ImPlotRect limits = ImPlot::GetPlotLimits();
					std::vector<double> xs;
					std::vector<double> ys;

					for (double t : rec.alpha_peak_times)
					{
						if (t < limits.X.Min || t > limits.X.Max)
							continue;

						const size_t idx = (size_t)(t * (double)rec.sampling_rate);
						if (idx < data[ch].size())
						{
							xs.push_back(t);
							ys.push_back((double)data[ch][idx]);
						}

						if (xs.size() > (size_t)REVIEW_MAX_MARKERS)
							break;
					}

					if (!xs.empty() && xs.size() <= (size_t)REVIEW_MAX_MARKERS)
						ImPlot::PlotScatter("detected alpha waves", xs.data(), ys.data(), (int)xs.size());
				}

				ImPlot::EndPlot();
			}
		}

		ImPlot::EndSubplots();
	}
}

template <typename T>
static void DrawReviewSinglePlot(const char* plot_title, const char* y_label,
	const std::vector<T>& data, double sampling_rate, double* x_min, double* x_max)
{
	if (ImPlot::BeginPlot(plot_title, ImVec2(-1, -1), REVIEW_PLOT_FLAGS))
	{
		ImPlot::SetupAxes("sec", y_label, ImPlotAxisFlags_None, ImPlotAxisFlags_AutoFit);
		ImPlot::SetupAxisLinks(ImAxis_X1, x_min, x_max);

		ImPlot::SetNextLineStyle(SIGNAL_LINE_COLOR, SIGNAL_LINE_WEIGHT);
		PlotVisibleRange(plot_title, data, 1.0 / sampling_rate);

		ImPlot::EndPlot();
	}
}

class MyApp : public App
{
public:
	MyApp() = default;
	~MyApp() = default;

	void StartUp()
	{
		const std::string default_path = DEFAULT_CSV_FILE_PATH;
		const size_t copied = default_path.copy(csv_path, sizeof(csv_path) - 1);
		csv_path[copied] = '\0';
	}

	void Update()
	{
		// 1. Show the big demo window (Most of the sample code is in ImGui::ShowDemoWindow()! You can browse its code to learn more about Dear ImGui!).
		if (show_demo_window)
			ImGui::ShowDemoWindow(&show_demo_window);

		const double targetFrameTime = 1.0 / 60.0;

		if (show_main_window)
		{
			DrawStartWindow();
		}
		else if (review_mode)
		{
			DrawReviewWindow();
		}
		else if (evaluate)
		{
			DrawMeasurementWindow();
		}

		std::this_thread::sleep_for(std::chrono::duration<double>(targetFrameTime));
	}

private:
	void DrawStartWindow()
	{
		// Fix nyitomeret (nem auto-magassag), hogy a forrasvalaszto, az utvonalmezo
		// es a ket gomb magyarazata is kifert; a felhasznalo atmeretezese megmarad.
		ImGui::SetNextWindowSize(ImVec2(620.0f, 260.0f), ImGuiCond_FirstUseEver);
		ImGui::Begin("Initialization", &show_main_window);

		// A sorrendnek egyeznie kell a Source enum sorrendjevel.
		static const char* const kSourceNames[] = { "Unicorn", "MindRove", "CSV", "Test signal" };

		int source_index = (int)selected_source;
		ImGui::SetNextItemWidth(220.0f);
		if (ImGui::Combo("Source", &source_index, kSourceNames, IM_ARRAYSIZE(kSourceNames)))
			selected_source = (Source)source_index;

		if (selected_source == Source::CSV)
		{
			ImGui::SetNextItemWidth(-1.0f);
			ImGui::InputText("##csv_path", csv_path, IM_ARRAYSIZE(csv_path));
			ImGui::TextDisabled("A munkakonyvtarhoz kepest relativ ut is jo.");
		}
		else if (selected_source == Source::UNICORN)
		{
			if (ImGui::Button("Scan", ImVec2(90.0f, 0.0f)))
			{
				unicorn_devices = EnumerateUnicornDevices(unicorn_scan_error);
				unicorn_device_index = 0;
			}

			ImGui::SameLine();

			if (!unicorn_devices.empty())
			{
				ImGui::SetNextItemWidth(220.0f);
				const char* current = unicorn_devices[unicorn_device_index].c_str();
				if (ImGui::BeginCombo("Device", current))
				{
					for (int i = 0; i < (int)unicorn_devices.size(); ++i)
					{
						const bool selected = (i == unicorn_device_index);
						if (ImGui::Selectable(unicorn_devices[i].c_str(), selected))
							unicorn_device_index = i;
						if (selected)
							ImGui::SetItemDefaultFocus();
					}
					ImGui::EndCombo();
				}
			}
			else if (!unicorn_scan_error.empty())
			{
				ImGui::TextColored(ImVec4(1.0f, 0.4f, 0.4f, 1.0f), "%s", unicorn_scan_error.c_str());
			}
			else
			{
				ImGui::TextDisabled("Scan: a parositott eszkozok listazasa");
			}
		}
		else if (selected_source == Source::MINDROVE)
		{
			// A ket MindRove eszkoz azonos board ID-val jelentkezik be, ezert a
			// tipust nem tudjuk kitalalni - itt kell megadni.
			static const char* const kDeviceNames[] = { "arc (EEG headset)", "armband (EMG)" };

			int device_index = (int)selected_mindrove_device;
			ImGui::SetNextItemWidth(220.0f);
			if (ImGui::Combo("Device type", &device_index, kDeviceNames, IM_ARRAYSIZE(kDeviceNames)))
				selected_mindrove_device = (MindRoveDevice)device_index;

			ImGui::TextDisabled((selected_mindrove_device == MindRoveDevice::ARMBAND)
				? "EMG: savszures, halozati notch, RMS burkolo"
				: "EEG: alfa/theta/beta elemzes");
		}

		ImGui::Separator();

		if (ImGui::Button("Begin", ImVec2(100.0f, 50.0f)))
		{
			StartAcquisition(selected_source, csv_path, SelectedUnicornSerial(), selected_mindrove_device);
			evaluate = true;
			review_mode = false;
			show_main_window = false;
		}

		// Review: a fajlt nem lejatsszuk, hanem egeszben betoltjuk es
		// szabadon gorgetheto/nagyithato formaban megmutatjuk.
		if (selected_source == Source::CSV)
		{
			ImGui::SameLine();
			if (ImGui::Button("Review", ImVec2(100.0f, 50.0f)))
			{
				StopAcquisition();
				StartReview(csv_path);
				review_mode = true;
				evaluate = false;
				show_main_window = false;
			}
			ImGui::SameLine();
			ImGui::TextDisabled("Begin = lejatszas valos idoben\nReview = teljes felvetel, gorgetheto");
		}

		const std::string error = CurrentError();
		if (!error.empty())
			ImGui::TextColored(ImVec4(1.0f, 0.4f, 0.4f, 1.0f), "%s", error.c_str());

		ImGui::End();
	}

	// Betoltott felvetel megjelenitese: ugyanazok a fulek, de az egesz felvetelre
	// es szabad pan/zoom-mal.
	void DrawReviewWindow()
	{
		const ImGuiViewport* viewport = ImGui::GetMainViewport();
		ImGui::SetNextWindowPos(viewport->WorkPos);
		ImGui::SetNextWindowSize(viewport->WorkSize);

		ImGui::Begin("EEG review", nullptr,
			ImGuiWindowFlags_NoTitleBar | ImGuiWindowFlags_NoResize | ImGuiWindowFlags_NoMove |
			ImGuiWindowFlags_NoCollapse | ImGuiWindowFlags_NoBringToFrontOnFocus |
			ImGuiWindowFlags_NoNavFocus);

		if (ImGui::Button("New session", ImVec2(120.0f, 0.0f)))
		{
			StopReview();
			last_reviewed = nullptr;
			review_mode = false;
			show_main_window = true;
		}
		ImGui::SameLine();

		if (g_review_loading.load())
		{
			ImGui::TextDisabled("Loading recording...");
			ImGui::End();
			return;
		}

		const std::shared_ptr<const Recording> rec = CurrentReview();
		if (!rec)
		{
			const std::string error = CurrentReviewError();
			ImGui::TextColored(ImVec4(1.0f, 0.4f, 0.4f, 1.0f), "%s",
				error.empty() ? "No recording loaded" : error.c_str());
			ImGui::End();
			return;
		}

		if (rec->mode == SignalMode::EMG)
		{
			ImGui::TextDisabled("%s   %.1f s   fs: %.0f Hz   %llu samples   device: %s (EMG)",
				RecordingFileName(rec->path).c_str(), rec->DurationSec(), rec->sampling_rate,
				(unsigned long long)rec->SampleCount(),
				rec->device.empty() ? "?" : rec->device.c_str());
		}
		else
		{
			ImGui::TextDisabled("%s   %.1f s   fs: %.0f Hz   %llu samples   %llu alpha peaks",
				RecordingFileName(rec->path).c_str(), rec->DurationSec(), rec->sampling_rate,
				(unsigned long long)rec->SampleCount(),
				(unsigned long long)rec->alpha_peak_times.size());
		}

		ImGui::SameLine();
		const bool fit_pressed = ImGui::Button("Fit", ImVec2(70.0f, 0.0f));
		ImGui::SameLine();
		ImGui::TextDisabled("huzas = gorgetes, goergo = nagyitas");

		// Uj felvetelnel egyszer a teljes hosszra allunk, utana a felhasznaloe a nezet.
		// A kozos idotartomanyt uj felvetelnel es a Fit gombra allitjuk vissza a
		// teljes hosszra; kozben az ImPlot irja, ahogy gorgetsz/nagyitasz.
		const bool new_recording = (rec.get() != last_reviewed);
		last_reviewed = rec.get();
		if (fit_pressed || new_recording)
		{
			review_x_min = rec->ViewStartSec();
			review_x_max = rec->DurationSec();
		}

		ImGui::Separator();

		if (ImGui::BeginTabBar("##review_views"))
		{
			if (ImGui::BeginTabItem("Raw"))
			{
				DrawReviewChannelGrid("##rv_raw", *rec, rec->raw, "microV (DC removed)", false, &review_x_min, &review_x_max);
				ImGui::EndTabItem();
			}

			if (rec->mode == SignalMode::EMG)
			{
				if (ImGui::BeginTabItem("EMG filtered"))
				{
					DrawReviewChannelGrid("##rv_emg_filt", *rec, rec->emg_filtered, "microV", false, &review_x_min, &review_x_max);
					ImGui::EndTabItem();
				}
				if (ImGui::BeginTabItem("EMG RMS envelope"))
				{
					DrawReviewChannelGrid("##rv_emg_rms", *rec, rec->emg_rms, "microV RMS", false, &review_x_min, &review_x_max);
					ImGui::EndTabItem();
				}
			}
			else
			{
				if (ImGui::BeginTabItem("Alpha 8-12 Hz"))
				{
					DrawReviewChannelGrid("##rv_alpha", *rec, rec->alpha, "microV", true, &review_x_min, &review_x_max);
					ImGui::EndTabItem();
				}
				if (ImGui::BeginTabItem("Theta 4-7 Hz"))
				{
					DrawReviewChannelGrid("##rv_theta", *rec, rec->theta, "microV", false, &review_x_min, &review_x_max);
					ImGui::EndTabItem();
				}
				if (ImGui::BeginTabItem("Beta 13-30 Hz"))
				{
					DrawReviewChannelGrid("##rv_beta", *rec, rec->beta, "microV", false, &review_x_min, &review_x_max);
					ImGui::EndTabItem();
				}
				if (ImGui::BeginTabItem("Occipital Alpha"))
				{
					DrawReviewSinglePlot("Occipital Alpha RMS (CH6-CH7-CH8)", "uV",
						rec->occipital_rms, (double)rec->sampling_rate, &review_x_min, &review_x_max);
					ImGui::EndTabItem();
				}
				if (ImGui::BeginTabItem("Theta/Beta Ratio"))
				{
					DrawReviewSinglePlot("Theta/Beta Power Ratio (CH1, CH3, CH5)", "theta/beta",
						rec->ratio, (double)rec->sampling_rate, &review_x_min, &review_x_max);
					ImGui::EndTabItem();
				}
			}

			ImGui::EndTabBar();
		}

		ImGui::End();
	}

	// Egyetlen, a kepernyot kitolto ablak: felul allapotsor, alatta savonkenti fulek.
	// Minden fulon ugyanaz a CHANNEL_GRID_ROWS x CHANNEL_GRID_COLS csatornaracs.
	void DrawMeasurementWindow()
	{
		const ImGuiViewport* viewport = ImGui::GetMainViewport();
		ImGui::SetNextWindowPos(viewport->WorkPos);
		ImGui::SetNextWindowSize(viewport->WorkSize);

		ImGui::Begin("EEG", nullptr,
			ImGuiWindowFlags_NoTitleBar | ImGuiWindowFlags_NoResize | ImGuiWindowFlags_NoMove |
			ImGuiWindowFlags_NoCollapse | ImGuiWindowFlags_NoBringToFrontOnFocus |
			ImGuiWindowFlags_NoNavFocus);

		const Source source = CurrentSource();
		const bool acquiring = g_acq_running.load();
		const bool paused = g_acq_paused.load();
		const bool can_pause = SourceSupportsPause(source);
		const RecordingStatus recording = GetRecordingStatus();
		const std::string recording_name = RecordingFileName(recording.path);

		// Bal oldalt valtozatlanul a New session gomb.
		if (ImGui::Button("New session", ImVec2(120.0f, 0.0f)))
		{
			StopAcquisition();
			show_main_window = true;
			evaluate = false;
		}

		ImGui::SameLine();
		ImGui::TextDisabled("source: %s   fs: %.0f Hz   window: %.1f s",
			SourceName(source), FS, WINDOW_SEC);

		// Munkamenet allapota.
		ImGui::SameLine();
		if (!acquiring)
		{
			const std::string error = CurrentError();
			if (error.empty())
				ImGui::TextDisabled("[stopped]");
			else
				ImGui::TextColored(ImVec4(1.0f, 0.4f, 0.4f, 1.0f), "%s", error.c_str());
		}
		else if (paused)
		{
			ImGui::TextDisabled("[paused]");
		}
		else
		{
			ImGui::TextDisabled("[running]");
		}

		// Rogzites allapota (korabban kulon Recording ablak volt).
		ImGui::SameLine();
		ImGui::TextDisabled("|");
		ImGui::SameLine();
		if (recording.active)
		{
			const double seconds = (recording.sampling_rate > 0.0f)
				? (double)recording.sample_count / (double)recording.sampling_rate
				: 0.0;
			ImGui::TextColored(ImVec4(1.0f, 0.3f, 0.3f, 1.0f), "REC %.1f s", seconds);
			ImGui::SameLine();
			ImGui::TextDisabled("%s  (%llu samples)", recording_name.c_str(), recording.sample_count);
		}
		else if (recording_name.empty())
		{
			ImGui::TextDisabled("rec -> %s", RECORD_DIR);
		}
		else
		{
			ImGui::TextDisabled("last: %s  (%llu samples)", recording_name.c_str(), recording.sample_count);
		}

		// Media-gombok a jobb felso sarokban: play/pause, stop, record.
		const float spacing = ImGui::GetStyle().ItemSpacing.x;
		const float group_width = MEDIA_BUTTON_SIZE * 3.0f + spacing * 2.0f;
		ImGui::SameLine(ImGui::GetContentRegionMax().x - group_width);

		// A bal oldali gomb harom allapotu, a media-lejatszok logikaja szerint:
		//   fut es nincs szunet -> Pause
		//   fut es szunetel     -> Continue
		//   nem fut             -> ujrainditas az elejerol
		if (!acquiring)
		{
			const char* restart_tip = can_pause ? "Replay from the beginning" : "Start session again";
			if (MediaButton("##play", MediaIcon::Play, true, restart_tip))
				StartAcquisition(CurrentSource(), CurrentCsvPath(), CurrentUnicornSerial(), CurrentMindRoveDevice());
		}
		else if (paused)
		{
			if (MediaButton("##play", MediaIcon::Play, can_pause, "Continue"))
				g_acq_paused.store(false);
		}
		else
		{
			const char* pause_tip = can_pause
				? "Pause"
				: "Elo eszkoznel nincs szunet - hasznald a Stop-ot";
			if (MediaButton("##pause", MediaIcon::Pause, can_pause, pause_tip))
				g_acq_paused.store(true);
		}

		ImGui::SameLine();
		if (MediaButton("##stop", MediaIcon::Stop, acquiring, "Stop session"))
			StopAcquisition();

		ImGui::SameLine();
		if (recording.active)
		{
			if (MediaButton("##rec", MediaIcon::RecordStop, true, "Stop recording"))
				StopRecording();
		}
		else
		{
			if (MediaButton("##rec", MediaIcon::Record, true, "Start recording"))
				StartRecording();
		}

		ImGui::Separator();

		const bool emg_mode = (g_signal_mode.load() == SignalMode::EMG);

		if (ImGui::BeginTabBar("##views"))
		{
			if (ImGui::BeginTabItem("Raw"))
			{
				DrawChannelGrid("##raw_grid", g_data_raw, "microV (DC removed)", true, false);
				ImGui::EndTabItem();
			}

			if (emg_mode)
			{
				if (ImGui::BeginTabItem("EMG filtered"))
				{
					DrawChannelGrid("##emg_filt_grid", g_data_emg_filtered, "microV", false, false);
					ImGui::EndTabItem();
				}
				if (ImGui::BeginTabItem("EMG RMS envelope"))
				{
					DrawChannelGrid("##emg_rms_grid", g_data_emg_rms, "microV RMS", false, false);
					ImGui::EndTabItem();
				}
				if (ImGui::BeginTabItem("Activation"))
				{
					DrawEmgActivation();
					ImGui::EndTabItem();
				}
			}
			else
			{
				if (ImGui::BeginTabItem("Alpha 8-12 Hz"))
				{
					DrawChannelGrid("##alpha_grid", g_data, "microV", false, true);
					ImGui::EndTabItem();
				}
				if (ImGui::BeginTabItem("Theta 4-7 Hz"))
				{
					DrawChannelGrid("##theta_grid", g_data_theta, "microV", false, false);
					ImGui::EndTabItem();
				}
				if (ImGui::BeginTabItem("Beta 13-30 Hz"))
				{
					DrawChannelGrid("##beta_grid", g_data_beta, "microV", false, false);
					ImGui::EndTabItem();
				}
				if (ImGui::BeginTabItem("Occipital Alpha"))
				{
					DrawOccipitalAlpha();
					ImGui::EndTabItem();
				}
				if (ImGui::BeginTabItem("Theta/Beta Ratio"))
				{
					DrawThetaBetaRatio();
					ImGui::EndTabItem();
				}
			}

			ImGui::EndTabBar();
		}

		ImGui::End();
	}

	bool show_demo_window = false;
	bool show_main_window = true;
	bool evaluate = false;
	bool review_mode = false;
	const Recording* last_reviewed = nullptr;   // uj felvetelnel egyszer teljes hosszra allunk

	// A review fulek kozos idotartomanya. Minden review plot erre a ket valtozora
	// hivatkozik SetupAxisLinks-szel, igy a nagyitas a fulek kozott is megmarad.
	double review_x_min = 0.0;
	double review_x_max = 0.0;

	// Az Initialization ablak valasztasa; a Begin gomb adja at a munkamenetnek.
	Source selected_source = DEFAULT_SOURCE;
	char csv_path[512] = {};

	// MindRove eszkoztipus; a Begin gomb adja at a munkamenetnek.
	MindRoveDevice selected_mindrove_device = MindRoveDevice::ARC;

	// Unicorn eszkozvalasztas (Scan gomb toltl fel).
	std::vector<std::string> unicorn_devices;
	int unicorn_device_index = 0;
	std::string unicorn_scan_error;

	std::string SelectedUnicornSerial() const
	{
		if (unicorn_device_index < 0 || unicorn_device_index >= (int)unicorn_devices.size())
			return std::string();

		return unicorn_devices[unicorn_device_index];
	}
};

// A last_peak_idx a munkamenet allapotabol jon, nem fuggveny-szintu static-bol:
// ujraindulaskor az elozo munkamenet vegen felvett index (pl. 2400) a refrakter
// vizsgalat miatt az uj munkamenet szinte teljes elso ablakaban elnyomna a
// csucsokat.
static bool Find_peak(const std::vector<float>& data, unsigned int idx, int& last_peak_idx) {
	float sample = data[idx];
	float sample_minus1;
	float sample_minus2;
	size_t len = data.size();

	if (idx == 0) {
		sample_minus1 = data[len - 1];
		sample_minus2 = data[len - 2];
	}
	else if (idx == 1) {
		sample_minus1 = data[idx - 1];
		sample_minus2 = data[len - 1];
	}
	else {
		sample_minus1 = data[idx - 1];
		sample_minus2 = data[idx - 2];
	}

	const float amplitude_threshold = 10.0f;
	const int refractory_samples = 12; // kb. 48 ms @ 250 Hz

	bool is_peak = (sample_minus1 > sample_minus2 &&
		sample_minus1 > sample &&
		std::fabs(sample_minus1) > amplitude_threshold);

	if (!is_peak)
		return false;

	int idx_int = static_cast<int>(idx);
	if (idx_int - last_peak_idx < refractory_samples)
		return false;

	last_peak_idx = idx_int;
	return true;
}

static double find_band_f(const std::vector<float>& ext_data, double fs, double band_low, double band_high, const char* label) {
	std::vector<float> data = ext_data;
	int N = data.size();

	if (N <= 0) {
		return -1;
	}

	for (int i = 0; i < N*3; i++) {
		data.push_back(0.0f);
	}

	N = data.size();
	
	// Allocate KISS FFT config
	kiss_fft_cfg cfg = kiss_fft_alloc(N, false, nullptr, nullptr);
	if (!cfg) {
		std::cerr << "Failed to allocate kiss_fft config" << std::endl;
		return 0.0;
	}

	// Prepare input and output buffers (complex)
	std::vector<kiss_fft_cpx> in(N);
	std::vector<kiss_fft_cpx> out(N);

	// Fill input, real samples, imag = 0
	for (int i = 0; i < N; i++) {
		double w = 0.5 * (1.0 - cos(2.0 * PI * i / (N - 1)));
		in[i].r = static_cast<float>(data[i] * w);
		in[i].i = 0.0f;
	}

	// Perform FFT
	kiss_fft(cfg, in.data(), out.data());

	// Free config
	free(cfg);

	// Find the bin with max magnitude
	double maxMag = 0.0;
	int maxBin = 0;
	std::cout << "N=" << N << std::endl;
	double freqRes = fs / N;  // frequency resolution (Hz per bin)

	const int margin_low = static_cast<int>(band_low / freqRes);
	const int margin_high = static_cast<int>(band_high / freqRes);

	// find peak in alpha region
	for (int i = margin_low; i < N / 2; ++i) {
		if (i > margin_high)
			break;
		double real = out[i].r;
		double imag = out[i].i;
		double mag = sqrt(real * real + imag * imag);
		if (mag > maxMag) {
			maxMag = mag;
			maxBin = i;
		}
	}

	// Convert bin number to frequency
	double band_f = maxBin * freqRes;
	std::cout << label << " frequency: " << band_f << " Hz" << std::endl;
	return band_f;
}

static double find_alpha_f(const std::vector<float>& ext_data, double fs) {
	return find_band_f(ext_data, fs, f_alpha_low, f_alpha_high, "Alpha");
}

static double find_theta_f(const std::vector<float>& ext_data, double fs) {
	return find_band_f(ext_data, fs, 4.0, 7.0, "Theta");
}

static double find_beta_f(const std::vector<float>& ext_data, double fs) {
	return find_band_f(ext_data, fs, 13.0, 30.0, "Beta");
}

static bool TryParseCsvRow(const std::string& line, std::array<float, 8>& sample) {
	std::stringstream ss(line);
	std::string cell;
	std::vector<float> row;

	// Pontosvesszos elvalaszto eseten a fajl jo esellyel olyan gepen keszult, ahol
	// a tizedesjel vesszo (pl. magyar Excel-export). Ilyenkor a "1,009" cellabol a
	// std::stof csendben 1.0-t csinalna: a felvetel elvesztene a tizedesjegyeit
	// ugy, hogy az adat kozben hihetonek latszik.
	const bool semicolon_separated = (line.find(';') != std::string::npos);
	const char delimiter = semicolon_separated ? ';' : ',';

	while (std::getline(ss, cell, delimiter))
	{
		if (semicolon_separated)
			std::replace(cell.begin(), cell.end(), ',', '.');

		if (cell.empty())
			continue;

		try
		{
			size_t consumed = 0;
			const float value = std::stof(cell, &consumed);

			// A cellanak maradek nelkul szamma kell alakulnia. Enelkul minden
			// "szam + szemet" alaku cella eszrevetlenul atmenne, csonkitott
			// ertekkel - nem csak a tizedesvesszos eset.
			while (consumed < cell.size() && std::isspace((unsigned char)cell[consumed]))
				consumed++;

			if (consumed != cell.size())
				return false;

			row.push_back(value);
		}
		catch (const std::exception&)
		{
			return false;
		}
	}

	if (row.size() < sample.size())
		return false;

	for (int i = 0; i < 8; ++i)
		sample[i] = row[i];

	return true;
}

static void InitializeSharedData(SharedData& target)
{
	std::lock_guard<std::mutex> lock(target.mtx);
	for (int ch = 0; ch < 8; ch++)
		target.data[ch].assign(fft_sample_size, 0.0f);
}

static void InitializeSharedVector(SharedVector& target)
{
	std::lock_guard<std::mutex> lock(target.mtx);
	target.points.assign(fft_sample_size, 0.0);
}

// A theta/beta arany szamitasa. Onmagaban nem ir sehova, igy az elo akvizicio es
// a felvetel-visszanezes ugyanazt a kepletet hasznalja.
static double ComputeThetaBetaRatio(
	const std::array<float, 8>& theta_sample,
	const std::array<float, 8>& beta_sample,
	std::array<double, 250>& theta_power_window,
	std::array<double, 250>& beta_power_window,
	int& power_window_index,
	int& power_window_count,
	double& theta_power_sum,
	double& beta_power_sum)
{
	double theta_power = 0.0;
	double beta_power = 0.0;
	const int ratio_channels[] = { 0, 2, 4 }; // CH1, CH3, CH5
	for (int ch : ratio_channels)
	{
		theta_power += theta_sample[ch] * theta_sample[ch];
		beta_power += beta_sample[ch] * beta_sample[ch];
	}
	theta_power /= 3.0;
	beta_power /= 3.0;

	theta_power_sum -= theta_power_window[power_window_index];
	beta_power_sum -= beta_power_window[power_window_index];

	theta_power_window[power_window_index] = theta_power;
	beta_power_window[power_window_index] = beta_power;

	theta_power_sum += theta_power;
	beta_power_sum += beta_power;

	power_window_index = (power_window_index + 1) % (int)theta_power_window.size();
	if (power_window_count < (int)theta_power_window.size())
		power_window_count++;

	const double theta_avg_power = theta_power_sum / std::max(1, power_window_count);
	const double beta_avg_power = beta_power_sum / std::max(1, power_window_count);
	return theta_avg_power / (beta_avg_power + 1e-6);
}

// Elo ag: a szamitott aranyt a korpufferbe irja.
static void UpdateThetaBetaRatio(
	const std::array<float, 8>& theta_sample,
	const std::array<float, 8>& beta_sample,
	int output_index,
	std::array<double, 250>& theta_power_window,
	std::array<double, 250>& beta_power_window,
	int& power_window_index,
	int& power_window_count,
	double& theta_power_sum,
	double& beta_power_sum)
{
	const double ratio = ComputeThetaBetaRatio(theta_sample, beta_sample,
		theta_power_window, beta_power_window,
		power_window_index, power_window_count, theta_power_sum, beta_power_sum);

	std::lock_guard<std::mutex> ratio_lock(g_theta_beta_ratio.mtx);
	if (output_index >= 0 && output_index < (int)g_theta_beta_ratio.points.size())
		g_theta_beta_ratio.points[output_index] = ratio;
}

struct AcquisitionState
{
	int iteration = 0;
	bool peak_detected = false;
	bool init_flag = false;
	int phase_counter = -1;
	int phase_shift = 0;
	int last_peak_idx = -1000;   // csucsdetektalas refrakter ideje, munkamenetenkent
	std::atomic<double> alpha_f{ f_alpha_center };
	std::atomic<bool> alpha_thread_running{ false };
	std::array<Iir::Butterworth::BandPass<4>, 8> alpha_filters;
	std::array<Iir::Butterworth::BandPass<4>, 8> theta_filters;
	std::array<Iir::Butterworth::BandPass<4>, 8> beta_filters;
	std::vector<float> posterior_trace;
	std::vector<float> theta_trace;
	std::vector<float> beta_trace;
	std::array<double, 250> theta_power_window{};
	std::array<double, 250> beta_power_window{};
	int power_window_index = 0;
	int power_window_count = 0;
	double theta_power_sum = 0.0;
	double beta_power_sum = 0.0;

	// EMG (armband) allapot. Csak EMG modban allitjuk be; EEG modban erintetlen
	// marad, hogy az eddigi numerikus viselkedes biztosan ne valtozzon.
	std::array<Iir::Butterworth::BandPass<4>, 8> emg_band_filters;
	std::array<std::array<Iir::Butterworth::BandStop<2>, 8>, EMG_MAX_NOTCH> emg_notch_filters;
	int emg_notch_count = 0;
	std::array<std::vector<float>, 8> emg_rms_history;   // a csuszoablak korpuffere
	std::array<double, 8> emg_rms_sumsq{};               // futo negyzetosszeg
	int emg_rms_window = 1;
	int emg_rms_index = 0;
	int emg_rms_count = 0;

	AcquisitionState(double sampling_rate, int phase_shift_degrees = 0,
		SignalMode mode = SignalMode::EEG)
		: phase_shift(phase_shift_degrees),
		posterior_trace(fft_sample_size, 0.0f),
		theta_trace(fft_sample_size, 0.0f),
		beta_trace(fft_sample_size, 0.0f)
	{
		for (int ch = 0; ch < 8; ch++)
		{
			alpha_filters[ch].setup(sampling_rate, f_alpha_center, filter_with);
			theta_filters[ch].setup(sampling_rate, f_theta_center, f_theta_width);
			beta_filters[ch].setup(sampling_rate, f_beta_center, f_beta_width);
		}

		if (mode == SignalMode::EMG)
			SetupEmg(sampling_rate);
	}

	void SetupEmg(double sampling_rate)
	{
		const double nyquist = sampling_rate * 0.5;

		// A savot a Nyquist ala huzzuk, kulonben az Iir ervenytelen egyutthatokat
		// szamolna. MindRove-nal (500 Hz) ez a teljes 20-240 Hz-et meghagyja.
		const double high = std::min(f_emg_high, nyquist * 0.9);
		const double low = std::min(f_emg_low, high * 0.5);
		const double center = (low + high) * 0.5;
		const double width = high - low;

		for (int ch = 0; ch < 8; ch++)
			emg_band_filters[ch].setup(sampling_rate, center, width);

		// Halozati zaj es felharmonikusai, ameddig a Nyquist engedi.
		emg_notch_count = 0;
		for (int k = 1; k <= EMG_MAX_NOTCH; ++k)
		{
			const double frequency = 50.0 * k;
			if (frequency >= nyquist * 0.95)
				break;

			for (int ch = 0; ch < 8; ch++)
				emg_notch_filters[emg_notch_count][ch].setup(sampling_rate, frequency, f_emg_notch_width);

			emg_notch_count++;
		}

		emg_rms_window = std::max(1, (int)(EMG_RMS_SEC * (float)sampling_rate));
		for (int ch = 0; ch < 8; ch++)
			emg_rms_history[ch].assign(emg_rms_window, 0.0f);

		emg_rms_sumsq.fill(0.0);
		emg_rms_index = 0;
		emg_rms_count = 0;

		std::cout << "EMG mode: band " << low << "-" << high << " Hz, "
			<< emg_notch_count << " notch, RMS window " << emg_rms_window
			<< " samples" << std::endl;
	}
};

// ---------------------------------------------------------------------------
// Valos ideju utemezes a rogzitett (CSV) es a szintetikus (TEST) forrashoz.
//
// Korabban mintankent fix 4 ms-ot aludtunk. A Windows idozito-granularitasa
// alapertelmezetten ~15,6 ms, ezert ebbol 250 Hz helyett ~64 minta/sec lett,
// es a hiba mintankent halmozodott. Itt abszolut hataridohoz igazitunk: a
// k-adik minta a start + k/FS idopontban esedekes. Ha lemaradtunk, a
// sleep_until azonnal visszater es a kovetkezo mintak "utolernek", igy az
// atlagos utem pontosan FS marad. A TimerResolutionGuard 1 ms-ra allitja a
// granularitast, hogy az utolerés ne nagy csomagokban tortenjen.
// ---------------------------------------------------------------------------
class TimerResolutionGuard
{
public:
	TimerResolutionGuard() : active_(timeBeginPeriod(1) == TIMERR_NOERROR) {}
	~TimerResolutionGuard() { if (active_) timeEndPeriod(1); }

	TimerResolutionGuard(const TimerResolutionGuard&) = delete;
	TimerResolutionGuard& operator=(const TimerResolutionGuard&) = delete;

private:
	bool active_;
};

class SamplePacer
{
public:
	explicit SamplePacer(double sampling_rate)
		: period_(sampling_rate > 0.0 ? 1.0 / sampling_rate : 0.0),
		start_(std::chrono::steady_clock::now()),
		emitted_(0)
	{
	}

	// Egy kibocsatott minta utan hivando.
	void WaitForNext()
	{
		if (period_ <= 0.0)
			return;

		++emitted_;
		std::this_thread::sleep_until(DueTime());
	}

	// Szunet utan hivando: a kezdopontot ugy tolja el, hogy az eddig kibocsatott
	// mintak epp most legyenek esedekesek. Enelkul a szunet ideje lemaradaskent
	// jelenne meg, es a folytatas gyorsitva "utolerne".
	void Rebase()
	{
		if (period_ <= 0.0)
			return;

		start_ += std::chrono::steady_clock::now() - DueTime();
	}

private:
	std::chrono::steady_clock::time_point DueTime() const
	{
		return start_ + std::chrono::duration_cast<std::chrono::steady_clock::duration>(
			std::chrono::duration<double>(period_ * (double)emitted_));
	}

	double period_;
	std::chrono::steady_clock::time_point start_;
	long long emitted_;
};

// Szunet eseten itt varakozik az akvizicios szal. Igazzal ter vissza, ha
// tenylegesen volt szunet - ilyenkor a hivonak ujra kell alapoznia az utemezot.
static bool WaitWhilePaused()
{
	if (!g_acq_paused.load())
		return false;

	while (g_acq_paused.load() && g_acq_running.load())
		std::this_thread::sleep_for(std::chrono::milliseconds(20));

	return true;
}

// Minden munkamenet indulasakor lefut, igy az ujraindulas tisztan az elejerol
// kezd: nem maradnak benne az elozo menet gorbei, csucsjelolesei es kurzora.
static void InitializeAcquisitionBuffers()
{
	{
		std::lock_guard<std::mutex> disp_lock(g_disp_iteration.mtx);
		g_disp_iteration.integer = 0;
	}
	{
		std::lock_guard<std::mutex> int_lock(g_int.mtx);
		g_int.integer = 0;
	}
	{
		std::lock_guard<std::mutex> points_lock(g_points.mtx);
		g_points.points.clear();
	}
	InitializeSharedData(g_data_raw);
	InitializeSharedData(g_data);
	InitializeSharedData(g_data_theta);
	InitializeSharedData(g_data_beta);
	InitializeSharedData(g_data_emg_filtered);
	InitializeSharedData(g_data_emg_rms);
	InitializeSharedVector(g_theta_beta_ratio);
}

// A korpuffer-index leptetese. Mindket feldolgozasi mod ezt hasznalja: enelkul
// nem mozdul a write-kurzor es nem valt ablakot a megjelenites. Igazzal ter
// vissza, ha epp korbefordultunk - az EEG ag ilyenkor inditja az FFT-t, az EMG
// ag csak az ablakszamlalot lepteti.
static bool AdvanceRingIndex(AcquisitionState& state)
{
	if (state.iteration == fft_sample_size - 1)
	{
		if (!state.init_flag)
			state.init_flag = true;

		state.iteration = 0;
		return true;
	}

	state.iteration++;
	return false;
}

// EEG profil: alfa/theta/beta szures, occipitalis atlag, csucsdetektalas es
// ablakonkenti FFT. A logika valtozatlan, csak kulon fuggvenybe emelve.
static void ProcessEegSample(const std::array<float, 8>& sample, AcquisitionState& state,
	int iteration, bool async_frequency_update)
{
	std::array<float, 8> filtered_sample{};
	std::array<float, 8> theta_sample{};
	std::array<float, 8> beta_sample{};
	for (int i = 0; i < 8; ++i)
	{
		filtered_sample[i] = state.alpha_filters[i].filter(sample[i]);
		theta_sample[i] = state.theta_filters[i].filter(sample[i]);
		beta_sample[i] = state.beta_filters[i].filter(sample[i]);
	}

	{
		std::lock_guard<std::mutex> filt_lock(g_data.mtx);
		for (int i = 0; i < 8; ++i)
			g_data.data[i][iteration] = filtered_sample[i];
	}
	{
		std::lock_guard<std::mutex> theta_lock(g_data_theta.mtx);
		for (int i = 0; i < 8; ++i)
			g_data_theta.data[i][iteration] = theta_sample[i];
	}
	{
		std::lock_guard<std::mutex> beta_lock(g_data_beta.mtx);
		for (int i = 0; i < 8; ++i)
			g_data_beta.data[i][iteration] = beta_sample[i];
	}

	UpdateThetaBetaRatio(theta_sample, beta_sample, iteration, state.theta_power_window, state.beta_power_window,
		state.power_window_index, state.power_window_count, state.theta_power_sum, state.beta_power_sum);

	state.theta_trace[iteration] = 0.0f;
	state.beta_trace[iteration] = 0.0f;
	for (int i = 0; i < 8; ++i)
	{
		state.theta_trace[iteration] += theta_sample[i];
		state.beta_trace[iteration] += beta_sample[i];
	}
	state.theta_trace[iteration] /= 8.0f;
	state.beta_trace[iteration] /= 8.0f;

	const float posterior_alpha = (filtered_sample[5] + filtered_sample[6] + filtered_sample[7]) / 3.0f;
	state.posterior_trace[iteration] = posterior_alpha;

	{
		std::lock_guard<std::mutex> points_lock(g_points.mtx);
		if (!g_points.points.empty() && g_points.points.front() == static_cast<double>(iteration))
			g_points.points.erase(g_points.points.begin());
	}

	if (state.init_flag && !state.peak_detected)
		state.peak_detected = Find_peak(state.posterior_trace, iteration, state.last_peak_idx);

	if (state.peak_detected)
	{
		if (state.phase_counter == -1)
		{
			const double step_time = 1.0 / FS;
			const double angular_frequency_rad = 2.0 * PI * state.alpha_f.load();
			const double angular_frequency = angular_frequency_rad * 180.0 / PI;
			const double phase_per_step = angular_frequency * step_time;

			if (state.phase_shift != 0)
				state.phase_counter = static_cast<int>(std::round(static_cast<double>(state.phase_shift) / phase_per_step));
			else
				state.phase_counter = 0;
		}
		else
		{
			state.phase_counter--;
		}

		if (state.phase_counter == 0)
		{
			std::lock_guard<std::mutex> points_lock(g_points.mtx);
			if (iteration > 1)
				g_points.points.push_back(static_cast<double>(iteration));

			state.peak_detected = false;
			state.phase_counter = -1;
		}
	}

	if (AdvanceRingIndex(state))
	{
		if (!async_frequency_update)
		{
			std::lock_guard<std::mutex> disp_lock(g_disp_iteration.mtx);
			g_disp_iteration.integer++;

			state.alpha_f.store(find_alpha_f(state.posterior_trace, FS));
			find_theta_f(state.theta_trace, FS);
			find_beta_f(state.beta_trace, FS);
		}
		else if (!state.alpha_thread_running.load())
		{
			{
				std::lock_guard<std::mutex> disp_lock(g_disp_iteration.mtx);
				g_disp_iteration.integer++;
			}

			state.alpha_thread_running.store(true);
			std::thread([&state,
				posterior_trace = state.posterior_trace,
				theta_trace = state.theta_trace,
				beta_trace = state.beta_trace]() {
				const double result = find_alpha_f(posterior_trace, FS);
				state.alpha_f.store(result);
				find_theta_f(theta_trace, FS);
				find_beta_f(beta_trace, FS);
				state.alpha_thread_running.store(false);
				}).detach();
		}
	}
}

// EMG profil (armband): savszures 20-240 Hz, halozati notch-ok, majd
// csatornankenti RMS burkolo ~100 ms-os csuszoablakkal. Az RMS mintankent O(1):
// futo negyzetosszeget vezetunk, es a kieso mintat vonjuk ki.
// Egy EMG minta szurese es RMS-e. Nem ir sem a korpufferbe, sem a review
// tomboibe, igy az elo ag es a felvetel-betoltes ugyanazt a szamitast hasznalja.
static void ComputeEmgSample(const std::array<float, 8>& sample, AcquisitionState& state,
	std::array<float, 8>& out_filtered, std::array<float, 8>& out_rms)
{
	for (int ch = 0; ch < 8; ++ch)
	{
		float value = state.emg_band_filters[ch].filter(sample[ch]);
		for (int n = 0; n < state.emg_notch_count; ++n)
			value = state.emg_notch_filters[n][ch].filter(value);

		out_filtered[ch] = value;

		// Csuszoablakos RMS: a legregebbi negyzet kivonasa, az ujnak hozzaadasa.
		const float oldest = state.emg_rms_history[ch][state.emg_rms_index];
		state.emg_rms_sumsq[ch] -= (double)oldest * (double)oldest;
		state.emg_rms_history[ch][state.emg_rms_index] = value;
		state.emg_rms_sumsq[ch] += (double)value * (double)value;

		if (state.emg_rms_sumsq[ch] < 0.0)
			state.emg_rms_sumsq[ch] = 0.0;   // lebegopontos maradek levagasa

		const int count = (state.emg_rms_count < state.emg_rms_window)
			? state.emg_rms_count + 1
			: state.emg_rms_window;

		out_rms[ch] = (float)std::sqrt(state.emg_rms_sumsq[ch] / (double)count);
	}

	state.emg_rms_index = (state.emg_rms_index + 1) % state.emg_rms_window;
	if (state.emg_rms_count < state.emg_rms_window)
		state.emg_rms_count++;
}

static void ProcessEmgSample(const std::array<float, 8>& sample, AcquisitionState& state, int iteration)
{
	std::array<float, 8> filtered{};
	std::array<float, 8> rms{};
	ComputeEmgSample(sample, state, filtered, rms);

	{
		std::lock_guard<std::mutex> lock(g_data_emg_filtered.mtx);
		for (int ch = 0; ch < 8; ++ch)
			g_data_emg_filtered.data[ch][iteration] = filtered[ch];
	}
	{
		std::lock_guard<std::mutex> lock(g_data_emg_rms.mtx);
		for (int ch = 0; ch < 8; ++ch)
			g_data_emg_rms.data[ch][iteration] = rms[ch];
	}

	if (AdvanceRingIndex(state))
	{
		std::lock_guard<std::mutex> disp_lock(g_disp_iteration.mtx);
		g_disp_iteration.integer++;
	}
}

// Kozos belepesi pont: rogzites, nyers puffer, majd a mod szerinti feldolgozas.
static void ProcessSample(const std::array<float, 8>& sample, AcquisitionState& state, bool async_frequency_update)
{
	RecordSample(sample);   // nyers minta rogzitese, meg a feldolgozas elott

	const int iteration = state.iteration;

	{
		std::lock_guard<std::mutex> raw_lock(g_data_raw.mtx);
		for (int i = 0; i < 8; ++i)
			g_data_raw.data[i][iteration] = sample[i];
	}

	if (g_signal_mode.load() == SignalMode::EMG)
		ProcessEmgSample(sample, state, iteration);
	else
		ProcessEegSample(sample, state, iteration, async_frequency_update);

	{
		std::lock_guard<std::mutex> int_lock(g_int.mtx);
		g_int.integer = state.iteration % fft_sample_size;
	}
}

// ---------------------------------------------------------------------------
// Review: a felvetel betoltese es egyszeri feldolgozasa.
// ---------------------------------------------------------------------------

// A "# fs=..." sort a rogzites irja a fajl elejere. Ha nincs (regebbi vagy
// idegen felvetel), marad az alapertelmezett 250 Hz.
static float ParseSamplingRateHeader(const std::string& line, float fallback)
{
	static const std::string prefix = "# fs=";
	if (line.size() <= prefix.size() || line.compare(0, prefix.size(), prefix) != 0)
		return fallback;

	try
	{
		const float value = std::stof(line.substr(prefix.size()));
		return (value > 0.0f) ? value : fallback;
	}
	catch (const std::exception&)
	{
		return fallback;
	}
}

// A "# device=..." sort a rogzites irja a fajl elejere.
static bool ParseDeviceHeader(const std::string& line, std::string& out_device)
{
	static const std::string prefix = "# device=";
	if (line.size() <= prefix.size() || line.compare(0, prefix.size(), prefix) != 0)
		return false;

	std::string value = line.substr(prefix.size());

	// Sorvegi szemet (CR, szokoz) levagasa.
	while (!value.empty() && std::isspace((unsigned char)value.back()))
		value.pop_back();

	if (value.empty())
		return false;

	out_device = value;
	return true;
}

struct RecordingHeader
{
	float sampling_rate = 250.0f;
	std::string device;                   // ures: ismeretlen (regi felvetel)
	SignalMode mode = SignalMode::EEG;
};

// A fajl elejen allo "#" sorokbol olvassa ki a mintavetelt es az eszkozt, majd
// visszatekeri a streamet, hogy a hivo elolrol dolgozhassa fel a fajlt.
// Fejlec nelkuli (regi vagy idegen) fajlnal marad a 250 Hz es az EEG mod.
static RecordingHeader ReadRecordingHeader(std::istream& stream)
{
	RecordingHeader header;

	const std::streampos start = stream.tellg();

	std::string line;
	int inspected = 0;
	while (inspected < 8 && std::getline(stream, line))
	{
		if (line.empty() || line[0] != '#')
			break;

		header.sampling_rate = ParseSamplingRateHeader(line, header.sampling_rate);
		ParseDeviceHeader(line, header.device);
		inspected++;
	}

	stream.clear();
	stream.seekg(start);

	if (header.device == "armband")
		header.mode = SignalMode::EMG;

	return header;
}

static std::shared_ptr<Recording> LoadRecording(const std::string& path, std::string& error)
{
	std::ifstream file(path);
	if (!file.is_open())
	{
		error = "Error opening recording: " + path;
		return nullptr;
	}

	std::shared_ptr<Recording> rec = std::make_shared<Recording>();
	rec->path = path;

	// Mintavetel es eszkoz a fajl eleji "#" sorokbol; ugyanaz az olvaso, mint a
	// valos ideju lejatszasnal.
	const RecordingHeader header = ReadRecordingHeader(file);
	rec->sampling_rate = header.sampling_rate;
	rec->device = header.device;
	rec->mode = header.mode;

	std::string line;
	while (std::getline(file, line))
	{
		std::array<float, 8> sample{};
		if (!TryParseCsvRow(line, sample))
		{
			rec->skipped_rows++;
			continue;
		}

		for (int ch = 0; ch < 8; ++ch)
			rec->raw[ch].push_back(sample[ch]);
	}

	const size_t n = rec->raw[0].size();
	if (n < 3)
	{
		error = "No usable data rows in: " + path;
		return nullptr;
	}

	// A szures a nyers (DC-t is tartalmazo) jelbol indul, ezert eloszor abbol
	// szamolunk, es csak utana vonjuk le a csatorna-atlagot a megjelenitendo
	// nyers gorbebol - ugyanugy, ahogy az elo Raw nezet teszi.
	// Ugyanazok a szurok, mint az elo agon: az AcquisitionState allitja be oket,
	// igy a szuroparameterek egy helyen maradnak.
	AcquisitionState state((double)rec->sampling_rate, 0, rec->mode);

	// Armband-felvetel: EMG-profil, az alfa/theta/beta elemzesnek izomjelen
	// nincs ertelme. Ugyanaz a ComputeEmgSample fut, mint az elo agon.
	if (rec->mode == SignalMode::EMG)
	{
		for (int ch = 0; ch < 8; ++ch)
		{
			rec->emg_filtered[ch].resize(n);
			rec->emg_rms[ch].resize(n);
		}

		std::array<float, 8> sample{};
		std::array<float, 8> filtered{};
		std::array<float, 8> rms{};

		for (size_t i = 0; i < n; ++i)
		{
			for (int ch = 0; ch < 8; ++ch)
				sample[ch] = rec->raw[ch][i];

			ComputeEmgSample(sample, state, filtered, rms);

			for (int ch = 0; ch < 8; ++ch)
			{
				rec->emg_filtered[ch][i] = filtered[ch];
				rec->emg_rms[ch][i] = rms[ch];
			}
		}

		RemoveChannelMean(rec->raw);
		return rec;
	}

	for (int ch = 0; ch < 8; ++ch)
	{
		rec->alpha[ch].resize(n);
		rec->theta[ch].resize(n);
		rec->beta[ch].resize(n);
	}
	rec->ratio.resize(n);

	std::array<double, 250> theta_window{};
	std::array<double, 250> beta_window{};
	int window_index = 0;
	int window_count = 0;
	double theta_sum = 0.0;
	double beta_sum = 0.0;

	std::vector<float> posterior(n, 0.0f);

	for (size_t i = 0; i < n; ++i)
	{
		std::array<float, 8> alpha_sample{};
		std::array<float, 8> theta_sample{};
		std::array<float, 8> beta_sample{};

		for (int ch = 0; ch < 8; ++ch)
		{
			const float raw_value = rec->raw[ch][i];
			alpha_sample[ch] = state.alpha_filters[ch].filter(raw_value);
			theta_sample[ch] = state.theta_filters[ch].filter(raw_value);
			beta_sample[ch] = state.beta_filters[ch].filter(raw_value);

			rec->alpha[ch][i] = alpha_sample[ch];
			rec->theta[ch][i] = theta_sample[ch];
			rec->beta[ch][i] = beta_sample[ch];
		}

		rec->ratio[i] = ComputeThetaBetaRatio(theta_sample, beta_sample,
			theta_window, beta_window, window_index, window_count, theta_sum, beta_sum);

		posterior[i] = (alpha_sample[5] + alpha_sample[6] + alpha_sample[7]) / 3.0f;
	}

	// Itt a felvetel sajat mintavetele szerint 1 masodperc az RMS ablak.
	ComputeOccipitalRms(rec->alpha, (int)rec->sampling_rate, rec->occipital_rms);

	// A megjelenitendo nyers gorbebol levonjuk a csatorna-atlagot; enelkul a
	// tobb tizezer uV-os DC eltolas mellett a jel nem latszana.
	RemoveChannelMean(rec->raw);

	// Alpha csucsok. Az elso ket mintat kihagyjuk: a Find_peak korbeforduló
	// indexkezelese a korpufferre valo, itt a tomb linearis.
	int last_peak_idx = -1000;
	for (size_t i = 2; i < n; ++i)
	{
		if (Find_peak(posterior, (unsigned int)i, last_peak_idx))
			rec->alpha_peak_times.push_back((double)i / (double)rec->sampling_rate);
	}

	return rec;
}

static std::thread g_review_thread;

static void StopReview()
{
	if (g_review_thread.joinable())
		g_review_thread.join();

	std::lock_guard<std::mutex> lock(g_review_mtx);
	g_review.reset();
	g_review_error.clear();
}

static void StartReview(const std::string& path)
{
	if (g_review_thread.joinable())
		g_review_thread.join();

	{
		std::lock_guard<std::mutex> lock(g_review_mtx);
		g_review.reset();
		g_review_error.clear();
	}

	g_review_loading.store(true);
	g_review_thread = std::thread([path]() {
		std::string error;
		std::shared_ptr<Recording> rec = LoadRecording(path, error);

		if (rec)
		{
			std::cout << "Review loaded: " << path << " ("
				<< rec->SampleCount() << " samples, "
				<< rec->DurationSec() << " s @ " << rec->sampling_rate << " Hz, "
				<< rec->alpha_peak_times.size() << " alpha peaks)" << std::endl;
		}
		else
		{
			std::cerr << error << "\n";
		}

		{
			std::lock_guard<std::mutex> lock(g_review_mtx);
			g_review = rec;
			g_review_error = error;
		}
		g_review_loading.store(false);
		});
}

static bool IsEscPressed()
{
	if (!_kbhit())
		return false;

	const int key = _getch();
	if (key == 27)
	{
		std::cout << "ESC pressed. Stopping acquisition.\n";
		g_acq_running.store(false);   // csak a munkamenetet allitja le, a programot nem
		return true;
	}

	return false;
}

static void RunMindRoveAcquisition()
{
	std::cout << "MindRove Acquisition" << std::endl;
	std::cout << "--------------------" << std::endl << std::endl;

	MindRoveInputParams params;
	if (MINDROVE_IP_ADDRESS[0] != '\0')
		params.ip_address = MINDROVE_IP_ADDRESS;
	if (MINDROVE_IP_PORT > 0)
		params.ip_port = MINDROVE_IP_PORT;

	BoardShim board(MINDROVE_BOARD_ID, params);
	bool session_prepared = false;
	bool stream_started = false;

	try
	{
		const int sampling_rate = BoardShim::get_sampling_rate(MINDROVE_BOARD_ID);
		SetSamplingRate((float)sampling_rate);   // FS/DT/WINDOW_SEC atvezetese (MindRove jellemzoen 500 Hz)
		std::cout << "Sampling Rate: " << sampling_rate << " Hz" << std::endl;

		// A board descriptor az arc-ra es az armbandre ugyanaz (kozos board ID),
		// ezert a csatornalistat is ugyanugy kapjuk. Kiirjuk, amit az eszkoz
		// tenylegesen jelent, mert ez az egyetlen tampont a kiosztashoz.
		const std::vector<int> eeg_channels = BoardShim::get_eeg_channels(MINDROVE_BOARD_ID);
		const std::vector<int> emg_channels = BoardShim::get_emg_channels(MINDROVE_BOARD_ID);
		std::cout << "MindRove device: " << MindRoveDeviceName(CurrentMindRoveDevice())
			<< ", eeg channels: " << eeg_channels.size()
			<< ", emg channels: " << emg_channels.size() << std::endl;

		if (eeg_channels.empty())
		{
			SetAcquisitionError("MindRove board returned no data channels.");
			return;
		}

		// Az arc kevesebb hasznos csatornat is adhat, mint 8; ez nem hiba. A
		// hianyzo helyeket nullaval toltjuk, hogy a fix 8-as tomb-meret maradjon.
		const int usable_channels = std::min((int)eeg_channels.size(), 8);
		if (usable_channels < 8)
		{
			std::cout << "Only " << usable_channels
				<< " channels reported; the rest will be zero-filled." << std::endl;
		}

		AcquisitionState state(FS, 0, g_signal_mode.load());

		board.prepare_session();
		session_prepared = true;
		board.start_stream();
		stream_started = true;

		std::cout << "MindRove stream started." << std::endl;

		while (g_acq_running)
		{
			if (IsEscPressed())
				break;

			const int available_samples = board.get_board_data_count();
			if (available_samples <= 0)
			{
				std::this_thread::sleep_for(std::chrono::milliseconds(2));
				continue;
			}

			const int samples_to_read = std::min(available_samples, 32);
			MindRoveArray<double, 2> data = board.get_board_data(samples_to_read, (int)MindRovePresets::DEFAULT_PRESET);
			const int sample_count = data.get_size(1);

			for (int sample_index = 0; sample_index < sample_count && g_acq_running; ++sample_index)
			{
				std::array<float, 8> sample{};   // a nem jelentett csatornak nullak maradnak
				for (int ch = 0; ch < usable_channels; ++ch)
					sample[ch] = static_cast<float>(data(eeg_channels[ch], sample_index));

				ProcessSample(sample, state, false);
			}
		}

		if (stream_started)
			board.stop_stream();
		if (session_prepared)
			board.release_session();

		std::cout << "MindRove stream stopped." << std::endl;
	}
	catch (const MindRoveException& ex)
	{
		if (stream_started)
			board.stop_stream();
		if (session_prepared)
			board.release_session();
		SetAcquisitionError(std::string("MindRove error: ") + ex.what());
	}
	catch (const std::exception& ex)
	{
		if (stream_started)
			board.stop_stream();
		if (session_prepared)
			board.release_session();
		SetAcquisitionError(std::string("MindRove std::exception: ") + ex.what());
	}
}

static void RunCsvAcquisition()
{
	const std::string csv_path = CurrentCsvPath();

	std::ifstream file(csv_path);
	if (!file.is_open())
	{
		SetAcquisitionError("Error opening CSV file: " + csv_path);
		return;
	}

	// A mintavetelt es az eszkozt a fajl eleji "#" sorok adjak meg, ha vannak;
	// enelkul (regebbi vagy idegen felvetel) marad a 250 Hz es az EEG mod.
	// Armband-felvetelt EMG-modban kell visszajatszani, kulonben az alfa/theta/
	// beta elemzes futna ra, aminek izomjelen nincs ertelme.
	const RecordingHeader header = ReadRecordingHeader(file);
	SetSamplingRate(header.sampling_rate);
	g_signal_mode.store(header.mode);

	std::cout << "Reading CSV file: " << csv_path << " @ " << header.sampling_rate << " Hz, device: "
		<< (header.device.empty() ? "unknown" : header.device)
		<< (header.mode == SignalMode::EMG ? " (EMG mode)" : "") << std::endl;

	AcquisitionState state(FS, 0, g_signal_mode.load());
	SamplePacer pacer(FS);
	std::string line;
	size_t csv_rows_read = 0;
	size_t csv_rows_skipped = 0;
	bool first_csv_row = true;

	while (g_acq_running)
	{
		if (WaitWhilePaused())
			pacer.Rebase();

		if (!g_acq_running || !std::getline(file, line))
			break;

		std::array<float, 8> sample{};
		if (!TryParseCsvRow(line, sample))
		{
			if (first_csv_row)
				std::cout << "First CSV row ignored because it does not contain 8 numeric values." << std::endl;

			csv_rows_skipped++;
			first_csv_row = false;
			continue;
		}
		first_csv_row = false;
		csv_rows_read++;

		ProcessSample(sample, state, false);

		pacer.WaitForNext();
	}

	std::cout << "CSV finished. Rows read: " << csv_rows_read
		<< ", skipped: " << csv_rows_skipped << std::endl;
	// Nem allitjuk le a programot: a munkamenet veget a Data_aquisition() jelzi
	// a g_acq_running torlesevel, a mar beolvasott adat a GUI-ban marad.
}

static void RunTestAcquisition()
{
	// Szintetikus jel: 250 Hz, 40 sec-es szemnyitas/szemcsukas ciklussal.
	SetSamplingRate(250.0f);

	AcquisitionState state(FS, 0, g_signal_mode.load());
	SamplePacer pacer(FS);
	float t = 0.0f;

	while (g_acq_running)
	{
		if (WaitWhilePaused())
			pacer.Rebase();

		if (!g_acq_running)
			break;

		std::array<float, 8> sample{};

		const float block_time = std::fmod(t, 40.0f);
		const bool eyes_closed = (block_time < 10.0f) || (block_time >= 20.0f && block_time < 30.0f);

		for (int ch = 0; ch < 8; ch++)
		{
			const float base_noise = ((rand() % 1000) / 1000.0f - 0.5f) * 8.0f;
			const float theta = static_cast<float>(6.0f * std::sin(2.0f * PI * 6.0f * t));
			const float beta = static_cast<float>(4.0f * std::sin(2.0f * PI * 20.0f * t));

			const bool posterior = (ch >= 5); // CH6-CH8

			float alpha_amp = 0.0f;
			if (posterior)
				alpha_amp = eyes_closed ? 45.0f : 10.0f;
			else
				alpha_amp = eyes_closed ? 8.0f : 5.0f;

			const float alpha = static_cast<float>(alpha_amp * std::sin(2.0f * PI * 10.0f * t));
			sample[ch] = alpha + theta + beta + base_noise;
		}

		ProcessSample(sample, state, true);

		t += DT;
		pacer.WaitForNext();
	}
}

static void RunUnicornAcquisition()
{
	std::cout << "Unicorn Acquisition Example" << std::endl;
	std::cout << "---------------------------" << std::endl << std::endl;

	// Variable to store error codes.
	int errorCode = UNICORN_ERROR_SUCCESS;

	// Structure that holds the handle for the currecnt session.
	UNICORN_HANDLE deviceHandle = 0;

	try
	{
		// Az eszkozt az Initialization ablakban valasztod ki (Scan gomb), a
		// sorozatszam a munkamenet beallitasaiban erkezik ide. Korabban itt egy
		// std::cin >> deviceId allt: a GUI mar a meresi nezetet mutatta, mikozben
		// a program a konzolablakra vart, ami lefagyasnak latszott.
		const std::string serial = CurrentUnicornSerial();
		if (serial.empty())
		{
			SetAcquisitionError("No Unicorn device selected. Press Scan in the Initialization window.");
			return;
		}

		// Open selected device.
		//-------------------------------------------------------------------------------------
		std::cout << "Trying to connect to '" << serial << "'." << std::endl;
		errorCode = UNICORN_OpenDevice(serial.c_str(), &deviceHandle);

		HandleError(errorCode);
		std::cout << "Connected to '" << serial << "'." << std::endl;
		std::cout << "Device Handle: " << deviceHandle << std::endl;


		float* acquisitionBuffer = NULL;

		// Initialize acquisition members.
		//-------------------------------------------------------------------------------------
		unsigned int numberOfChannelsToAcquire = 0;
		errorCode = UNICORN_GetNumberOfAcquiredChannels(deviceHandle, &numberOfChannelsToAcquire);
		HandleError(errorCode);

		UNICORN_AMPLIFIER_CONFIGURATION configuration;
		errorCode = UNICORN_GetConfiguration(deviceHandle, &configuration);
		HandleError(errorCode);

		int samplingRate = UNICORN_SAMPLING_RATE;
		SetSamplingRate((float)samplingRate);   // FS/DT/WINDOW_SEC atvezetese a Unicorn rataja szerint

		// Print acquisition configuration
		std::cout << std::endl;
		std::cout << "Acquisition Configuration:" << std::endl;
		std::cout << "Sampling Rate: " << samplingRate << "Hz" << std::endl;
		std::cout << "Frame Length: " << FRAME_LENGTH << std::endl;
		std::cout << "Number Of Acquired Channels: " << numberOfChannelsToAcquire << std::endl;
		std::cout << "Data Acquisition Length: " << ACQUISITION_DURATION_S << "s" << std::endl;

		//get phase shift
		int phase_shift = 45;

		// Allocate memory for the acquisition buffer.
		int acquisitionBufferLength = numberOfChannelsToAcquire * FRAME_LENGTH;
		acquisitionBuffer = new float[acquisitionBufferLength];

		std::array<uint32_t, 8> eeg_channel_indices{};
		for (int i = 0; i < 8; ++i)
		{
			std::string channel_name = "EEG " + std::to_string(i + 1);
			errorCode = UNICORN_GetChannelIndex(deviceHandle, channel_name.c_str(), &eeg_channel_indices[i]);
			HandleError(errorCode);
		}

		try
		{
			// Start data acquisition.
			//-------------------------------------------------------------------------------------
			errorCode = UNICORN_StartAcquisition(deviceHandle, TESTSIGNAL_ENABLED);
			HandleError(errorCode);
			std::cout << std::endl << "Data acquisition started." << std::endl;

			// Szurok, korpufferek es a peak/FFT allapot egy helyen
			AcquisitionState state((double)samplingRate, phase_shift);

			// Acquisition loop.
			//-------------------------------------------------------------------------------------
			while (g_acq_running)
			{
				if (IsEscPressed())
					break;

				// 1) Egy frame beolvasása a Unicornból
				errorCode = UNICORN_GetData(
					deviceHandle,
					FRAME_LENGTH,
					acquisitionBuffer,
					acquisitionBufferLength
				);
				HandleError(errorCode);

				// 2) Acquisition buffer -> EEG csatornák (uV)
				std::array<float, 8> channel_buffer{};
				for (int i = 0; i < 8; ++i)
					channel_buffer[i] = acquisitionBuffer[eeg_channel_indices[i]];

				// 3) Szures, korpuffer-frissites, peak-detektalas es FFT: kozos ag
				ProcessSample(channel_buffer, state, false);
			}
			// Stop data acquisition.
				//-------------------------------------------------------------------------------------
			errorCode = UNICORN_StopAcquisition(deviceHandle);
			HandleError(errorCode);
			std::cout << std::endl << "Data acquisition stopped." << std::endl;
		}
		catch (int errorCode)
		{
			// Write error message to console if something goes wrong.
			PrintErrorMessage(errorCode);
		}
		catch (...)
		{
			// Write error message to console if something goes wrong.
			std::cout << std::endl << "An unknown error occurred." << std::endl;
		}

		// Free memory of the acquisition buffer if necessary.
		if (acquisitionBuffer != NULL)
		{
			delete[] acquisitionBuffer;
			acquisitionBuffer = NULL;
		}


		// Close device.
		//-------------------------------------------------------------------------------------
		errorCode = UNICORN_CloseDevice(&deviceHandle);
		HandleError(errorCode);
		std::cout << "Disconnected from Unicorn." << std::endl;
	}
	catch (int errorCode)
	{
		// Write error message to console if something goes wrong.
		PrintErrorMessage(errorCode);
	}
	catch (...)
	{
		// Write error message to console if something goes wrong.
		std::cout << std::endl << "An unknown error occurred." << std::endl;
	}
}

void Data_aquisition()
{
	InitializeAcquisitionBuffers();

	const Source source = CurrentSource();

	// A modot az adataramlas elott kell beallitani, ugyanugy, mint a
	// mintaveteli ratat. A CSV ag ezt felulirhatja a fajl "# device=" fejlece
	// alapjan, mielott az elso mintat feldolgozna.
	g_signal_mode.store(SignalModeFor(source, CurrentMindRoveDevice()));

	switch (source)
	{
	case Source::MINDROVE:
		RunMindRoveAcquisition();   // az FS-t a get_sampling_rate szerint allitja
		break;
	case Source::CSV:
		RunCsvAcquisition();
		break;
	case Source::TEST:
		RunTestAcquisition();
		break;
	case Source::UNICORN:
	default:
		RunUnicornAcquisition();    // az FS-t a UNICORN_SAMPLING_RATE szerint allitja
		break;
	}

	// Barhogy is ert veget (kerésre, hibaval vagy a forras kifogyasaval), innentol
	// nincs futo munkamenet. A GUI ezt latja, es ujat lehet inditani.
	g_acq_running.store(false);
}

// The method throws an exception and forwards the error code if something goes wrong.
//-------------------------------------------------------------------------------------
void HandleError(int errorCode)
{
	if (errorCode != UNICORN_ERROR_SUCCESS)
	{
		throw errorCode;
	}
}

// The method prints an error messag to the console according to the error code.
//-------------------------------------------------------------------------------------
void PrintErrorMessage(int errorCode)
{
	std::cout << std::endl << "An error occurred. Error Code: " << errorCode << " - ";
	std::cout << UNICORN_GetLastErrorText();
	std::cout << std::endl;
}

void GUI11()
{
	MyApp app;
	app.Run();
}

int main(int, char**)
{
	// 1 ms-os idozito-granularitas a program teljes futasara (lasd SamplePacer).
	TimerResolutionGuard timer_resolution;

	// Az akviziciot mar nem itt inditjuk: a forrast az Initialization ablakban
	// lehet valasztani, es a Begin gomb hivja a StartAcquisition()-t.
	GUI11();

	g_app_running.store(false);
	StopAcquisition();
	StopReview();
	StopRecording();

	return 0;
}
