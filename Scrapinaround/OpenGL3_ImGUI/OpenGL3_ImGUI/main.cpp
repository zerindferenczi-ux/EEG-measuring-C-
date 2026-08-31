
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
#include <chrono>
#include <fstream>
#include <string>
#include <unordered_map>
#include <algorithm>

#include "kiss_fft.h"
#include "Iir.h"

#define DATA_FILE				"data.bin"		// The name of the file which is storing acquired data.
#define ACQUISITION_DURATION_S	10.0f			// The acquisition duration in seconds.
#define FRAME_LENGTH			1				// The number of samples acquired per get data call.
#define TESTSIGNAL_ENABLED		TRUE			// Flag to enable or disable testsignal.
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


// Include unicorn header-file.
#include "unicorn.h"
#include "board_shim.h"

// Include unicorn lib.
#pragma comment(lib, "Unicorn.lib")

void HandleError(int errorCode);
void PrintErrorMessage(int errorCode);

enum class Source { UNICORN, MINDROVE, CSV, TEST };
const Source g_source = Source::CSV;   // <-- forrasvaltashoz csak ezt az egy sort kell atirni
const char* CSV_FILE_PATH = R"(..\Teszt\Peterson\Petedefocus.csv)";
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
SharedInt g_int;
SharedInt g_disp_iteration;
SharedVector g_points;
SharedVector g_theta_beta_ratio;

std::atomic<bool> g_running{ true };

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
	float sampling_rate = 0.0f;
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
	g_recorder.sampling_rate = FS;

	// Mindket sort kihagyja a TryParseCsvRow visszajatszaskor (nem parse-olhato szam).
	g_recorder.file << "# fs=" << FS << "\n";
	g_recorder.file << "EEG 1, EEG 2, EEG 3, EEG 4, EEG 5, EEG 6, EEG 7, EEG 8\n";

	g_recorder.active.store(true);
	std::cout << "Recording started: " << path << " @ " << FS << " Hz" << std::endl;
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

	std::cout << "Recording stopped: " << g_recorder.path
		<< " (" << g_recorder.sample_count << " samples)" << std::endl;
}

// Az akvizicios szalrol hivando, mintankent.
static void RecordSample(const std::array<float, 8>& sample)
{
	if (!g_recorder.active.load(std::memory_order_relaxed))
		return;

	std::lock_guard<std::mutex> lock(g_recorder.mtx);
	if (!g_recorder.file.is_open())   // a GUI kozben leallithatta
		return;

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

static void DrawRecordingControls()
{
	const RecordingStatus status = GetRecordingStatus();

	// Csak a fajlnev, kulonben az auto-meretezo ablak a teljes utvonaltol szetterul.
	const std::string name = status.path.substr(status.path.find_last_of("\\/") + 1);

	if (status.active)
	{
		if (ImGui::Button("Stop recording", ImVec2(150.0f, 0.0f)))
			StopRecording();

		const double seconds = (status.sampling_rate > 0.0f)
			? (double)status.sample_count / (double)status.sampling_rate
			: 0.0;

		ImGui::SameLine();
		ImGui::TextColored(ImVec4(1.0f, 0.3f, 0.3f, 1.0f), "REC  %.1f s", seconds);
		ImGui::Text("%s", name.c_str());
		ImGui::TextDisabled("%llu samples @ %.0f Hz", status.sample_count, status.sampling_rate);
	}
	else
	{
		if (ImGui::Button("Start recording", ImVec2(150.0f, 0.0f)))
			StartRecording();

		if (name.empty())
			ImGui::TextDisabled("%s", RECORD_DIR);
		else
			ImGui::TextDisabled("last: %s (%llu samples)", name.c_str(), status.sample_count);
	}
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

// Piros fuggoleges vonal: a korpufferben eppen ott tart a kiiras.
// BeginPlot/EndPlot kozott hivando.
static void PlotWriteCursor(int write_index, int display_iteration)
{
	double xs[] = { ((double)write_index / FS) + (double)display_iteration * WINDOW_SEC };
	ImPlot::SetNextLineStyle(ImVec4(1, 0, 0, 1), 4.0f);
	ImPlot::PlotInfLines("current space", xs, 1, ImPlotItemFlags_NoLegend, true);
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

	if (remove_mean)
		RemoveChannelMean(local_data);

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
				ImPlot::SetupAxes("sec", y_label, PLOT_AXIS_FLAGS, PLOT_AXIS_FLAGS);
				ImPlot::SetNextLineStyle(SIGNAL_LINE_COLOR, SIGNAL_LINE_WEIGHT);
				ImPlot::PlotLine(plot_title.c_str(), local_data[ch].data(), (int)local_data[ch].size(),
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

	const int size = (int)local_data[5].size();

	static std::vector<float> occ_alpha;
	if ((int)occ_alpha.size() != size)
		occ_alpha.resize(size);

	for (int i = 0; i < size; i++)
		occ_alpha[i] = (local_data[5][i] + local_data[6][i] + local_data[7][i]) / 3.0f;

	static std::vector<float> occ_alpha_rms;
	occ_alpha_rms.resize(size);

	const int rms_window = 250; // 1 sec @ 250 Hz

	for (int i = 0; i < size; i++)
	{
		float sumsq = 0.0f;
		int count = 0;

		for (int k = std::max(0, i - rms_window + 1); k <= i; k++)
		{
			sumsq += occ_alpha[k] * occ_alpha[k];
			count++;
		}

		occ_alpha_rms[i] = (count > 0) ? std::sqrt(sumsq / count) : 0.0f;
	}

	SetupNextPlotView(HasDisplayWindowChanged("##occ_alpha_tab", iteration));
	if (ImPlot::BeginPlot("Occipital Alpha RMS (CH6-CH7-CH8)", ImVec2(-1, -1), PLOT_FLAGS))
	{
		ImPlot::SetupAxes("sec", "uV", PLOT_AXIS_FLAGS, PLOT_AXIS_FLAGS);
		ImPlot::SetNextLineStyle(SIGNAL_LINE_COLOR, SIGNAL_LINE_WEIGHT);
		ImPlot::PlotLine("Occ Alpha RMS", occ_alpha_rms.data(), (int)occ_alpha_rms.size(),
			DT, WINDOW_SEC * iteration, ImPlotItemFlags_NoLegend);
		PlotWriteCursor(local_index, iteration);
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
		ImPlot::SetupAxes("sec", "theta/beta", PLOT_AXIS_FLAGS, PLOT_AXIS_FLAGS);
		ImPlot::SetNextLineStyle(SIGNAL_LINE_COLOR, SIGNAL_LINE_WEIGHT);
		ImPlot::PlotLine("Theta/Beta", local_ratio.data(), (int)local_ratio.size(),
			DT, WINDOW_SEC * iteration, ImPlotItemFlags_NoLegend);
		PlotWriteCursor(local_index, iteration);
		ImPlot::EndPlot();
	}
}

// A rogzites sajat kis kerete, a fo ablak folott.
static void DrawRecordingWindow()
{
	const ImGuiViewport* viewport = ImGui::GetMainViewport();
	ImGui::SetNextWindowPos(
		ImVec2(viewport->WorkPos.x + viewport->WorkSize.x - 300.0f, viewport->WorkPos.y + 40.0f),
		ImGuiCond_FirstUseEver);

	ImGui::Begin("Recording", nullptr, ImGuiWindowFlags_AlwaysAutoResize);
	DrawRecordingControls();
	ImGui::End();
}

class MyApp : public App
{
public:
	MyApp() = default;
	~MyApp() = default;

	void StartUp()
	{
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
		else if (evaluate)
		{
			DrawMeasurementWindow();
			DrawRecordingWindow();
		}

		std::this_thread::sleep_for(std::chrono::duration<double>(targetFrameTime));
	}

private:
	void DrawStartWindow()
	{
		ImGui::SetNextWindowSize(ImVec2(320.0f, 0.0f), ImGuiCond_FirstUseEver);
		ImGui::Begin("Inicialization", &show_main_window);

		ImGui::Text("Source: %s", SourceName(g_source));
		ImGui::Separator();

		if (ImGui::Button("Begin", ImVec2(100.0f, 50.0f)))
		{
			evaluate = true;
			show_main_window = false;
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

		ImGui::TextDisabled("source: %s   fs: %.0f Hz   window: %.1f s",
			SourceName(g_source), FS, WINDOW_SEC);
		ImGui::Separator();

		if (ImGui::BeginTabBar("##views"))
		{
			if (ImGui::BeginTabItem("Raw"))
			{
				DrawChannelGrid("##raw_grid", g_data_raw, "microV (DC removed)", true, false);
				ImGui::EndTabItem();
			}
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

			ImGui::EndTabBar();
		}

		ImGui::End();
	}

	bool show_demo_window = false;
	bool show_main_window = true;
	bool evaluate = false;
};

static bool Find_peak(const std::vector<float>& data, unsigned int idx) {
	static int last_peak_idx = -1000;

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
	const char delimiter = (line.find(';') != std::string::npos) ? ';' : ',';

	while (std::getline(ss, cell, delimiter))
	{
		if (cell.empty())
			continue;

		try
		{
			row.push_back(std::stof(cell));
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
	const double ratio = theta_avg_power / (beta_avg_power + 1e-6);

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

	AcquisitionState(double sampling_rate, int phase_shift_degrees = 0)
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
		const auto due = start_ + std::chrono::duration_cast<std::chrono::steady_clock::duration>(
			std::chrono::duration<double>(period_ * (double)emitted_));
		std::this_thread::sleep_until(due);
	}

private:
	double period_;
	std::chrono::steady_clock::time_point start_;
	long long emitted_;
};

static void InitializeAcquisitionBuffers()
{
	g_disp_iteration.integer = 0;
	InitializeSharedData(g_data_raw);
	InitializeSharedData(g_data);
	InitializeSharedData(g_data_theta);
	InitializeSharedData(g_data_beta);
	InitializeSharedVector(g_theta_beta_ratio);
}

static void ProcessSample(const std::array<float, 8>& sample, AcquisitionState& state, bool async_frequency_update)
{
	RecordSample(sample);   // nyers minta rogzitese, meg a feldolgozas elott

	const int iteration = state.iteration;

	{
		std::lock_guard<std::mutex> raw_lock(g_data_raw.mtx);
		for (int i = 0; i < 8; ++i)
			g_data_raw.data[i][iteration] = sample[i];
	}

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
		state.peak_detected = Find_peak(state.posterior_trace, iteration);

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

	if (iteration == fft_sample_size - 1)
	{
		if (!state.init_flag)
			state.init_flag = true;

		state.iteration = 0;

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
	else
	{
		state.iteration++;
	}

	{
		std::lock_guard<std::mutex> int_lock(g_int.mtx);
		g_int.integer = state.iteration % fft_sample_size;
	}
}

static bool IsEscPressed()
{
	if (!_kbhit())
		return false;

	const int key = _getch();
	if (key == 27)
	{
		std::cout << "ESC pressed. Exiting loop.\n";
		g_running = false;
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

		const std::vector<int> eeg_channels = BoardShim::get_eeg_channels(MINDROVE_BOARD_ID);
		if (eeg_channels.size() < 8)
		{
			std::cerr << "MindRove board returned fewer than 8 EEG channels." << std::endl;
			g_running = false;
			return;
		}

		AcquisitionState state(FS);

		board.prepare_session();
		session_prepared = true;
		board.start_stream();
		stream_started = true;

		std::cout << "MindRove stream started." << std::endl;

		while (g_running)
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

			for (int sample_index = 0; sample_index < sample_count && g_running; ++sample_index)
			{
				std::array<float, 8> sample{};
				for (int ch = 0; ch < 8; ++ch)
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
		std::cerr << "MindRove error: " << ex.what() << std::endl;
		if (stream_started)
			board.stop_stream();
		if (session_prepared)
			board.release_session();
		g_running = false;
	}
	catch (const std::exception& ex)
	{
		std::cerr << "MindRove std::exception: " << ex.what() << std::endl;
		if (stream_started)
			board.stop_stream();
		if (session_prepared)
			board.release_session();
		g_running = false;
	}
}

static void RunCsvAcquisition()
{
	// Rogzitett CSV: 250 Hz-es felvetel.
	SetSamplingRate(250.0f);

	std::ifstream file(CSV_FILE_PATH);
	if (!file.is_open())
	{
		std::cerr << "Error opening CSV file: " << CSV_FILE_PATH << "\n";
		g_running = false;
		return;
	}

	std::cout << "Reading CSV file: " << CSV_FILE_PATH << std::endl;

	AcquisitionState state(FS);
	SamplePacer pacer(FS);
	std::string line;
	size_t csv_rows_read = 0;
	size_t csv_rows_skipped = 0;
	bool first_csv_row = true;

	while (g_running && std::getline(file, line))
	{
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
	g_running = false;
}

static void RunTestAcquisition()
{
	// Szintetikus jel: 250 Hz, 40 sec-es szemnyitas/szemcsukas ciklussal.
	SetSamplingRate(250.0f);

	AcquisitionState state(FS);
	SamplePacer pacer(FS);
	float t = 0.0f;

	while (g_running)
	{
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
		// Get available devices.
		//-------------------------------------------------------------------------------------

		// Get number of available devices.
		unsigned int availableDevicesCount = 0;
		errorCode = UNICORN_GetAvailableDevices(NULL, &availableDevicesCount, TRUE);
		HandleError(errorCode);

		if (availableDevicesCount < 1)
		{
			std::cout << "No device available. Please pair with a Unicorn device first.";
			errorCode = UNICORN_ERROR_GENERAL_ERROR;
			HandleError(errorCode);
		}

		//Get available device serials.
		UNICORN_DEVICE_SERIAL* availableDevices = new UNICORN_DEVICE_SERIAL[availableDevicesCount];
		errorCode = UNICORN_GetAvailableDevices(availableDevices, &availableDevicesCount, TRUE);
		HandleError(errorCode);

		//Print available device serials.
		std::cout << "Available devices:" << std::endl;
		for (unsigned int i = 0; i < availableDevicesCount; i++)
		{
			std::cout << "#" << i << ": " << availableDevices[i] << std::endl;
		}

		// Request device selection.
		std::cout << "\nSelect device by ID #";
		unsigned int deviceId;
		std::cin >> deviceId;
		if (deviceId >= availableDevicesCount || deviceId < 0)
			errorCode = UNICORN_ERROR_GENERAL_ERROR;

		HandleError(errorCode);

		// Open selected device.
		//-------------------------------------------------------------------------------------
		std::cout << "Trying to connect to '" << availableDevices[deviceId] << "'." << std::endl;
		errorCode = UNICORN_OpenDevice(availableDevices[deviceId], &deviceHandle);

		HandleError(errorCode);
		std::cout << "Connected to '" << availableDevices[deviceId] << "'." << std::endl;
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
			while (g_running)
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

		// Free memory of the device buffer if necessary.
		if (availableDevices != NULL)
		{
			delete[] availableDevices;
			availableDevices = NULL;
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

	switch (g_source)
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

	std::thread t1(Data_aquisition);

	GUI11();

	g_running = false;

	if (t1.joinable())
		t1.join();

	StopRecording();

	std::cout << "Join the Line:\n";
	std::cout << "Wait for 5 seconds\n";

	return 0;
}
