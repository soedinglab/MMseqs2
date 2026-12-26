#define XXH_INLINE_ALL
#include "xxhash.h"

#include "S3Client.h"
#include "Debug.h"
#include "FastSort.h"
#include "FileUtil.h"
#include "Util.h"

#include <algorithm>
#include <cerrno>
#include <csignal>
#include <condition_variable>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <map>
#include <mutex>
#include <unistd.h>
#include <sys/stat.h>

#ifdef HAVE_S3
#include <curl/curl.h>
#include <openssl/evp.h>
#include <openssl/hmac.h>
#endif

bool S3Client::enabled = false;
const int S3Client::OBJECT_FD;
const size_t S3Client::SEGMENT_SIZE;

#ifdef HAVE_S3
static std::string bucket;
static std::string keyPrefix;
static std::string region;
static std::string endpoint;
static std::string host;
static bool isPathStyle = false;
static std::string stagingDirectory;

struct S3Credentials {
    std::string accessKey;
    std::string secretKey;
    std::string sessionToken;
    time_t expiration;
};
static S3Credentials credentials;
static bool isInstanceRole = false;
static bool isRefreshing = false;
static time_t nextRefreshTime = 0;
static std::string metadataToken;
static time_t metadataTokenExpiration = 0;
static CURL *metadataCurl = NULL;
static std::mutex credentialsMutex;

static std::vector<CURL *> freeHandles;
static size_t handlesInUse = 0;
static size_t cleanupHandlesInUse = 0;
static size_t maxHandles = 1;
static const size_t CLEANUP_CONNECTIONS = 32;
static std::mutex handleMutex;
// never freed
static std::condition_variable &handleCondition = *new std::condition_variable();

struct S3Upload {
    std::string objectPath;
    std::string stagingName;
    // written or hole bytes
    std::vector<size_t> coveredBytes;
    std::vector<size_t> holeBytes;
    std::vector<char> isUploaded;
    // -1 if not open
    std::vector<int> segmentFds;
    std::vector<size_t> writtenEnds;
};
static std::map<int, S3Upload> uploads;
static std::mutex uploadMutex;

struct S3StagedSegment {
    size_t segment;
    int fd;
    size_t dataSize;
};

static std::string toHex(const std::string &data) {
    static const char digits[] = "0123456789abcdef";
    std::string hex(2 * data.size(), '0');
    for (size_t i = 0; i < data.size(); i++) {
        hex[2 * i] = digits[static_cast<unsigned char>(data[i]) >> 4];
        hex[2 * i + 1] = digits[static_cast<unsigned char>(data[i]) & 15];
    }
    return hex;
}

static std::string sha256(const std::string &data) {
    unsigned char digest[EVP_MAX_MD_SIZE];
    unsigned int size = 0;
    EVP_Digest(data.data(), data.size(), digest, &size, EVP_sha256(), NULL);
    return std::string((const char *) digest, size);
}

static std::string hmac(const std::string &key, const std::string &data) {
    unsigned char digest[EVP_MAX_MD_SIZE];
    unsigned int size = 0;
    HMAC(EVP_sha256(), key.data(), static_cast<int>(key.size()), (const unsigned char *) data.data(), data.size(), digest, &size);
    return std::string((const char *) digest, size);
}

static std::string md5Base64(const std::string &data) {
    unsigned char digest[EVP_MAX_MD_SIZE];
    unsigned int size = 0;
    EVP_Digest(data.data(), data.size(), digest, &size, EVP_md5(), NULL);
    unsigned char encoded[4 * ((EVP_MAX_MD_SIZE + 2) / 3) + 1];
    int encodedSize = EVP_EncodeBlock(encoded, digest, static_cast<int>(size));
    return std::string((const char *) encoded, encodedSize);
}

static const char UNSIGNED_PAYLOAD[] = "UNSIGNED-PAYLOAD";

// SigV4
static std::string getAuthorization(const std::string &method, const std::string &path, const std::string &query, std::vector<std::pair<std::string, std::string> > headers,
                                    const S3Credentials &used) {
    SORT_SERIAL(headers.begin(), headers.end());
    std::string canonicalHeaders;
    std::string signedHeaders;
    std::string amzDate;
    for (size_t i = 0; i < headers.size(); i++) {
        canonicalHeaders += headers[i].first + ":" + headers[i].second + "\n";
        signedHeaders += (i > 0 ? ";" : "") + headers[i].first;
        if (headers[i].first == "x-amz-date") {
            amzDate = headers[i].second;
        }
    }
    std::string scope = amzDate.substr(0, 8) + "/" + region + "/s3/aws4_request";
    std::string canonicalQuery = (query.empty() || query.find('=') != std::string::npos) ? query : query + "=";
    std::string request = method + "\n" + path + "\n" + canonicalQuery + "\n" + canonicalHeaders + "\n" + signedHeaders + "\n" + UNSIGNED_PAYLOAD;
    std::string stringToSign = "AWS4-HMAC-SHA256\n" + amzDate + "\n" + scope + "\n" + toHex(sha256(request));
    std::string key = hmac(hmac(hmac(hmac("AWS4" + used.secretKey, amzDate.substr(0, 8)), region), "s3"), "aws4_request");
    return "AWS4-HMAC-SHA256 Credential=" + used.accessKey + "/" + scope + ",SignedHeaders=" + signedHeaders + ",Signature=" + toHex(hmac(key, stringToSign));
}

// UriEncode of SigV4
static std::string uriEncode(const std::string &value, bool encodeSlash) {
    std::string encoded;
    for (size_t i = 0; i < value.size(); i++) {
        unsigned char c = value[i];
        if ((c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z') || (c >= '0' && c <= '9') || c == '-' || c == '_' || c == '.' || c == '~' || (c == '/' && encodeSlash == false)) {
            encoded += c;
        } else {
            char hex[4];
            snprintf(hex, sizeof(hex), "%%%02X", c);
            encoded += hex;
        }
    }
    return encoded;
}

static std::string getXmlValue(const std::string &xml, const std::string &tag) {
    size_t begin = xml.find("<" + tag + ">");
    size_t end = xml.find("</" + tag + ">");
    if (begin == std::string::npos || end == std::string::npos || end < begin) {
        return "";
    }
    begin += tag.size() + 2;
    return xml.substr(begin, end - begin);
}

static std::string unescapeXml(const std::string &text) {
    const char *entities[][2] = { { "&amp;", "&" }, { "&lt;", "<" }, { "&gt;", ">" }, { "&quot;", "\"" }, { "&apos;", "'" } };
    std::string plain;
    for (size_t i = 0; i < text.size(); i++) {
        size_t entity = 0;
        while (entity < ARRAY_SIZE(entities) && text.compare(i, strlen(entities[entity][0]), entities[entity][0]) != 0) {
            entity++;
        }
        if (entity < ARRAY_SIZE(entities)) {
            plain += entities[entity][1];
            i += strlen(entities[entity][0]) - 1;
        } else {
            plain += text[i];
        }
    }
    return plain;
}

static std::string getJsonValue(const std::string &json, const std::string &name) {
    size_t at = json.find("\"" + name + "\"");
    at = (at == std::string::npos) ? at : json.find(':', at);
    size_t begin = (at == std::string::npos) ? at : json.find('"', at);
    size_t end = (begin == std::string::npos) ? begin : json.find('"', begin + 1);
    return (end == std::string::npos) ? "" : json.substr(begin + 1, end - begin - 1);
}

// real path without the leading /
static std::string getObjectPath(const std::string &fileName) {
    std::string path = FileUtil::getRealPathFromSymLink(FileUtil::dirName(fileName) + "/.") + "/" + FileUtil::baseName(fileName);
    return path.substr(path.find_first_not_of('/'));
}

// a hash first spreads the keys over S3 partitions
static std::string getSegmentObjectKey(const std::string &objectPath, size_t segment) {
    char hash[3];
    snprintf(hash, sizeof(hash), "%02x", static_cast<unsigned int>(XXH64(objectPath.data(), objectPath.size(), 0) & 0xFF));
    return keyPrefix + hash + "/" + objectPath + "/" + SSTR(segment);
}

static size_t appendBody(char *data, size_t size, size_t count, void *body) {
    ((std::string *) body)->append(data, size * count);
    return size * count;
}

static long requestMetadata(const char *method, const std::string &path, const std::string &header, std::string &body) {
    if (metadataCurl == NULL) {
        metadataCurl = curl_easy_init();
    }
    body.clear();
    struct curl_slist *list = curl_slist_append(NULL, header.c_str());
    curl_easy_reset(metadataCurl);
    curl_easy_setopt(metadataCurl, CURLOPT_URL, ("http://169.254.169.254/latest/" + path).c_str());
    curl_easy_setopt(metadataCurl, CURLOPT_CUSTOMREQUEST, method);
    curl_easy_setopt(metadataCurl, CURLOPT_HTTPHEADER, list);
    curl_easy_setopt(metadataCurl, CURLOPT_NOSIGNAL, 1L);
    // ignore http_proxy
    curl_easy_setopt(metadataCurl, CURLOPT_PROXY, "");
    curl_easy_setopt(metadataCurl, CURLOPT_CONNECTTIMEOUT, 2L);
    curl_easy_setopt(metadataCurl, CURLOPT_TIMEOUT, 5L);
    curl_easy_setopt(metadataCurl, CURLOPT_WRITEFUNCTION, appendBody);
    curl_easy_setopt(metadataCurl, CURLOPT_WRITEDATA, &body);
    CURLcode code = curl_easy_perform(metadataCurl);
    curl_slist_free_all(list);
    long status = 0;
    curl_easy_getinfo(metadataCurl, CURLINFO_RESPONSE_CODE, &status);
    return (code == CURLE_OK) ? status : 0;
}

// IMDSv2
static bool getInstanceMetadata(const std::string &path, std::string &value) {
    for (int attempt = 0; attempt < 3; attempt++) {
        time_t now = time(NULL);
        if (metadataToken.empty() || now + 60 >= metadataTokenExpiration) {
            if (requestMetadata("PUT", "api/token", "X-aws-ec2-metadata-token-ttl-seconds: 21600", metadataToken) != 200) {
                metadataToken.clear();
                continue;
            }
            metadataTokenExpiration = now + 21600;
        }
        long status = requestMetadata("GET", "meta-data/" + path, "X-aws-ec2-metadata-token: " + metadataToken, value);
        if (status == 200) {
            return true;
        }
        if (status == 401) {
            metadataToken.clear();
        }
    }
    return false;
}

static bool loadInstanceCredentials(S3Credentials &loaded) {
    std::string roles;
    std::string json;
    if (getInstanceMetadata("iam/security-credentials/", roles) == false) {
        return false;
    }
    std::string role = roles.substr(0, roles.find('\n'));
    if (role.empty() || getInstanceMetadata("iam/security-credentials/" + role, json) == false) {
        return false;
    }
    loaded.accessKey = getJsonValue(json, "AccessKeyId");
    loaded.secretKey = getJsonValue(json, "SecretAccessKey");
    loaded.sessionToken = getJsonValue(json, "Token");
    struct tm expiration;
    memset(&expiration, 0, sizeof(expiration));
    std::string expirationValue = getJsonValue(json, "Expiration");
    if (loaded.accessKey.empty() || loaded.secretKey.empty() || strptime(expirationValue.c_str(), "%Y-%m-%dT%H:%M:%SZ", &expiration) == NULL) {
        return false;
    }
    loaded.expiration = timegm(&expiration);
    return true;
}

// one thread renews the role credentials
static S3Credentials getCredentials(const S3Credentials *expired) {
    std::unique_lock<std::mutex> lock(credentialsMutex);
    time_t now = time(NULL);
    bool isExpired = expired != NULL && expired->accessKey == credentials.accessKey && expired->sessionToken == credentials.sessionToken;
    if (isInstanceRole == false || isRefreshing || now < nextRefreshTime || (isExpired == false && now + 900 < credentials.expiration)) {
        return credentials;
    }
    isRefreshing = true;
    nextRefreshTime = now + 10;
    lock.unlock();
    S3Credentials loaded;
    bool isLoaded = loadInstanceCredentials(loaded);
    lock.lock();
    isRefreshing = false;
    if (isLoaded) {
        credentials = loaded;
    }
    return credentials;
}

// cleanup requests have their own connections
static CURL *acquireHandle(bool isCleanup) {
    std::unique_lock<std::mutex> lock(handleMutex);
    while (isCleanup ? cleanupHandlesInUse == CLEANUP_CONNECTIONS : handlesInUse == maxHandles) {
        handleCondition.wait(lock);
    }
    CURL *curl = NULL;
    if (freeHandles.empty()) {
        curl = curl_easy_init();
    } else {
        curl = freeHandles.back();
        freeHandles.pop_back();
    }
    (isCleanup ? cleanupHandlesInUse : handlesInUse)++;
    return curl;
}

static void releaseHandle(CURL *curl, bool isCleanup) {
    std::lock_guard<std::mutex> lock(handleMutex);
    freeHandles.push_back(curl);
    (isCleanup ? cleanupHandlesInUse : handlesInUse)--;
    handleCondition.notify_all();
}

struct S3Request {
    S3Request(const char *method, const std::string &objectKey) : method(method), objectKey(objectKey), upload(NULL), uploadFd(-1), uploadSize(0), uploadDataSize(0), download(NULL), downloadSize(0) {}
    const char *method;
    std::string objectKey;
    std::string query;
    std::vector<std::pair<std::string, std::string> > headers;
    const char *upload;
    int uploadFd;
    size_t uploadSize;
    // holes past it
    size_t uploadDataSize;
    std::string uploadName;
    char *download;
    size_t downloadSize;
};

struct S3Transfer {
    CURL *curl;
    const S3Request *request;
    std::string body;
    size_t sent;
    size_t received;
    bool isTooLong;
    int readError;
    size_t readErrorOffset;
};

static size_t onBody(char *data, size_t size, size_t count, void *pointer) {
    S3Transfer &transfer = *(S3Transfer *) pointer;
    const S3Request &request = *transfer.request;
    size_t bytes = size * count;
    long status = 0;
    curl_easy_getinfo(transfer.curl, CURLINFO_RESPONSE_CODE, &status);
    if (status / 100 != 2 || request.download == NULL) {
        return appendBody(data, size, count, &transfer.body);
    }
    if (transfer.received + bytes > request.downloadSize) {
        transfer.isTooLong = true;
        return 0;
    }
    memcpy(request.download + transfer.received, data, bytes);
    transfer.received += bytes;
    return bytes;
}

static size_t onUpload(char *buffer, size_t size, size_t count, void *pointer) {
    S3Transfer &transfer = *(S3Transfer *) pointer;
    const S3Request &request = *transfer.request;
    size_t bytes = std::min(size * count, request.uploadSize - transfer.sent);
    for (size_t done = 0; done < bytes;) {
        if (transfer.sent + done >= request.uploadDataSize) {
            memset(buffer + done, 0, bytes - done);
            break;
        }
        ssize_t readSize = pread(request.uploadFd, buffer + done, bytes - done, transfer.sent + done);
        if (readSize < 0 && errno == EINTR) {
            continue;
        }
        if (readSize <= 0) {
            transfer.readError = (readSize < 0) ? errno : -1;
            transfer.readErrorOffset = transfer.sent + done;
            return CURL_READFUNC_ABORT;
        }
        done += readSize;
    }
    transfer.sent += bytes;
    return bytes;
}

static int onSeek(void *pointer, curl_off_t offset, int origin) {
    if (origin != SEEK_SET) {
        return CURL_SEEKFUNC_CANTSEEK;
    }
    ((S3Transfer *) pointer)->sent = offset;
    return CURL_SEEKFUNC_OK;
}

static std::string getObjectUri(const std::string &objectKey) {
    return "s3://" + bucket + "/" + objectKey;
}

// AWS SDK standard retries with full jitter
static long perform(const S3Request &request, std::string &body, bool mayFail) {
    const std::string path = uriEncode(isPathStyle ? "/" + bucket + (request.objectKey.empty() ? "" : "/" + request.objectKey) : "/" + request.objectKey, false);
    const std::string url = endpoint + path + (request.query.empty() ? "" : "?" + request.query);
    time_t failedSince = 0;
    time_t throttledSince = 0;
    time_t warnedAt = 0;
    unsigned int attempts = 0;
    unsigned int failedAttempts = 0;
    unsigned int seed = static_cast<unsigned int>(time(NULL)) ^ static_cast<unsigned int>((size_t) &request);
    bool isExpired = false;
    S3Credentials used;
    CURL *curl = acquireHandle(mayFail);
    for (;;) {
        used = getCredentials(isExpired ? &used : NULL);
        char amzDate[17];
        time_t now = time(NULL);
        struct tm utc;
        gmtime_r(&now, &utc);
        strftime(amzDate, sizeof(amzDate), "%Y%m%dT%H%M%SZ", &utc);
        std::vector<std::pair<std::string, std::string> > headers = request.headers;
        headers.push_back(std::make_pair("host", host));
        headers.push_back(std::make_pair("x-amz-content-sha256", UNSIGNED_PAYLOAD));
        headers.push_back(std::make_pair("x-amz-date", std::string(amzDate)));
        if (used.sessionToken.empty() == false) {
            headers.push_back(std::make_pair("x-amz-security-token", used.sessionToken));
        }
        struct curl_slist *list = NULL;
        for (size_t i = 0; i < headers.size(); i++) {
            list = curl_slist_append(list, (headers[i].first + ": " + headers[i].second).c_str());
        }
        list = curl_slist_append(list, ("Authorization: " + getAuthorization(request.method, path, request.query, headers, used)).c_str());
        list = curl_slist_append(list, "Expect:");

        S3Transfer transfer = { curl, &request, std::string(), 0, 0, false, 0, 0 };
        curl_easy_reset(curl);
        curl_easy_setopt(curl, CURLOPT_URL, url.c_str());
        curl_easy_setopt(curl, CURLOPT_HTTPHEADER, list);
        curl_easy_setopt(curl, CURLOPT_NOSIGNAL, 1L);
        curl_easy_setopt(curl, CURLOPT_PATH_AS_IS, 1L);
        curl_easy_setopt(curl, CURLOPT_TCP_KEEPALIVE, 1L);
        curl_easy_setopt(curl, CURLOPT_CONNECTTIMEOUT, 10L);
        curl_easy_setopt(curl, CURLOPT_LOW_SPEED_LIMIT, 1024L);
        curl_easy_setopt(curl, CURLOPT_LOW_SPEED_TIME, 60L);
        curl_easy_setopt(curl, CURLOPT_WRITEFUNCTION, onBody);
        curl_easy_setopt(curl, CURLOPT_WRITEDATA, &transfer);
        if (strcmp(request.method, "PUT") == 0) {
            curl_easy_setopt(curl, CURLOPT_UPLOAD, 1L);
            curl_easy_setopt(curl, CURLOPT_READFUNCTION, onUpload);
            curl_easy_setopt(curl, CURLOPT_READDATA, &transfer);
            curl_easy_setopt(curl, CURLOPT_SEEKFUNCTION, onSeek);
            curl_easy_setopt(curl, CURLOPT_SEEKDATA, &transfer);
            curl_easy_setopt(curl, CURLOPT_INFILESIZE_LARGE, (curl_off_t) request.uploadSize);
        } else if (request.upload != NULL) {
            curl_easy_setopt(curl, CURLOPT_POSTFIELDS, request.upload);
            curl_easy_setopt(curl, CURLOPT_POSTFIELDSIZE_LARGE, (curl_off_t) request.uploadSize);
        }
        CURLcode code = curl_easy_perform(curl);
        curl_slist_free_all(list);
        long status = 0;
        curl_easy_getinfo(curl, CURLINFO_RESPONSE_CODE, &status);
        std::string errorCode = getXmlValue(transfer.body, "Code");
        std::string error;
        unsigned int baseMilliseconds = 50;
        isExpired = false;
        bool isFatal = false;
        if (transfer.readError != 0) {
            error = "cannot read " + request.uploadName + " at " + SSTR(transfer.readErrorOffset) + ": " + (transfer.readError > 0 ? strerror(transfer.readError) : "unexpected end of file");
            isFatal = true;
        } else if (transfer.isTooLong) {
            error = "received more than " + SSTR(request.downloadSize) + " bytes";
            isFatal = true;
        } else if (code != CURLE_OK) {
            error = curl_easy_strerror(code);
        } else if (status == 503 || status == 429 || errorCode == "SlowDown") {
            error = "HTTP " + SSTR(status) + " " + errorCode;
            baseMilliseconds = 1000;
        } else if (status == 500 || status == 502 || status == 504 || errorCode == "RequestTimeout" || errorCode == "InternalError") {
            error = "HTTP " + SSTR(status) + " " + errorCode;
        } else if ((status == 400 || status == 403) && (errorCode == "ExpiredToken" || errorCode == "TokenRefreshRequired")) {
            error = "HTTP " + SSTR(status) + " " + errorCode;
            isExpired = true;
        } else if (status / 100 == 2 && request.download != NULL && transfer.received != request.downloadSize) {
            error = "received " + SSTR(transfer.received) + " of " + SSTR(request.downloadSize) + " bytes";
            isFatal = true;
        }
        if (error.empty()) {
            releaseHandle(curl, mayFail);
            if (status / 100 != 2 && mayFail == false) {
                std::string message = getXmlValue(transfer.body, "Message");
                Debug(Debug::ERROR) << "Cannot " << request.method << " " << getObjectUri(request.objectKey) << ": HTTP " << status << (errorCode.empty() ? "" : " " + errorCode)
                                    << (message.empty() ? "" : ": " + message) << "\n";
                EXIT(EXIT_FAILURE);
            }
            body.swap(transfer.body);
            return status;
        }
        bool isThrottled = baseMilliseconds > 50;
        attempts++;
        now = time(NULL);
        throttledSince = isThrottled ? (throttledSince == 0 ? now : throttledSince) : 0;
        if (isFatal || (isThrottled && now - throttledSince >= 3600) || (isThrottled == false && (FileUtil::hasFailedTooLong(failedSince, failedAttempts) || (mayFail && failedAttempts >= 5)))) {
            releaseHandle(curl, mayFail);
            if (mayFail) {
                body = error;
                return 0;
            }
            Debug(Debug::ERROR) << "Cannot " << request.method << " " << getObjectUri(request.objectKey) << ": " << error << "\n"
                                << (isFatal ? "" : "Run the same command again\n");
            EXIT(EXIT_FAILURE);
        }
        if (attempts == 10 || (warnedAt != 0 && now - warnedAt >= 600)) {
            warnedAt = now;
            Debug(Debug::WARNING) << "Retrying " << request.method << " " << getObjectUri(request.objectKey) << " after " << attempts << " attempts: " << error << "\n";
        }
        unsigned long maxMilliseconds = std::min(20000UL, static_cast<unsigned long>(baseMilliseconds) << std::min(attempts - 1, 10u));
        usleep((rand_r(&seed) % (maxMilliseconds + 1)) * 1000);
    }
}

static void putSegment(int fd, const std::string &stagingName, const std::string &objectPath, size_t segment, size_t size, size_t dataSize) {
    S3Request request("PUT", getSegmentObjectKey(objectPath, segment));
    request.uploadFd = fd;
    request.uploadName = stagingName;
    request.uploadSize = size;
    request.uploadDataSize = dataSize;
    std::string body;
    perform(request, body, false);
}

void S3Client::init(const std::string &uri, const std::string &directory, int threads) {
    size_t slash = uri.find('/', 5);
    bucket = Util::startWith("s3://", uri) ? uri.substr(5, slash - std::min(slash, (size_t) 5)) : "";
    if (bucket.empty()) {
        Debug(Debug::ERROR) << "--s3-tmp " << uri << " is not s3://bucket or s3://bucket/prefix\n";
        EXIT(EXIT_FAILURE);
    }
    std::string prefix = (slash == std::string::npos) ? "" : uri.substr(slash + 1);
    prefix.erase(prefix.find_last_not_of('/') + 1);
    keyPrefix = prefix.empty() ? "" : prefix + "/";
    stagingDirectory = directory;
    maxHandles = std::max(1, threads);
    if (curl_global_init(CURL_GLOBAL_DEFAULT) != CURLE_OK) {
        Debug(Debug::ERROR) << "Cannot initialize libcurl\n";
        EXIT(EXIT_FAILURE);
    }
    // CURLOPT_NOSIGNAL does not block SIGPIPE
    signal(SIGPIPE, SIG_IGN);
    const char *accessKey = getenv("AWS_ACCESS_KEY_ID");
    const char *secretKey = getenv("AWS_SECRET_ACCESS_KEY");
    const char *sessionToken = getenv("AWS_SESSION_TOKEN");
    if (accessKey != NULL && *accessKey != '\0' && secretKey != NULL && *secretKey != '\0') {
        credentials.accessKey = accessKey;
        credentials.secretKey = secretKey;
        credentials.sessionToken = (sessionToken != NULL) ? sessionToken : "";
        credentials.expiration = 0;
    } else {
        isInstanceRole = loadInstanceCredentials(credentials);
        if (isInstanceRole == false) {
            Debug(Debug::ERROR) << "--s3-tmp needs credentials in AWS_ACCESS_KEY_ID and AWS_SECRET_ACCESS_KEY or an instance role\n";
            EXIT(EXIT_FAILURE);
        }
    }
    const char *regionName = getenv("AWS_REGION");
    regionName = (regionName != NULL && *regionName != '\0') ? regionName : getenv("AWS_DEFAULT_REGION");
    if (regionName != NULL && *regionName != '\0') {
        region = regionName;
    } else if (getInstanceMetadata("placement/region", region) == false || region.empty()) {
        Debug(Debug::ERROR) << "--s3-tmp needs the region in AWS_REGION or AWS_DEFAULT_REGION\n";
        EXIT(EXIT_FAILURE);
    }
    const char *endpointUrl = getenv("AWS_ENDPOINT_URL_S3");
    endpointUrl = (endpointUrl != NULL && *endpointUrl != '\0') ? endpointUrl : getenv("AWS_ENDPOINT_URL");
    if (endpointUrl != NULL && *endpointUrl != '\0') {
        endpoint = endpointUrl;
        endpoint.erase(endpoint.find_last_not_of('/') + 1);
        size_t hostBegin = endpoint.find("://");
        if (hostBegin == std::string::npos || endpoint.find('/', hostBegin + 3) != std::string::npos) {
            Debug(Debug::ERROR) << "The S3 endpoint " << endpointUrl << " is not http(s)://host[:port]\n";
            EXIT(EXIT_FAILURE);
        }
        host = endpoint.substr(hostBegin + 3);
        isPathStyle = true;
    } else {
        isPathStyle = bucket.find('.') != std::string::npos;
        host = isPathStyle ? "s3." + region + ".amazonaws.com" : bucket + ".s3." + region + ".amazonaws.com";
        endpoint = "https://" + host;
    }
    enabled = true;
    char hostName[256] = "";
    gethostname(hostName, sizeof(hostName) - 1);
    S3Request check("PUT", keyPrefix + "access_check/" + hostName + "." + SSTR(getpid()));
    std::string body;
    perform(check, body, false);
    removeObjects(std::vector<std::string>(1, check.objectKey));
}

static std::string getSegmentStagingName(const std::string &stagingName, size_t segment) {
    return (segment == 0) ? stagingName : stagingName + "." + SSTR(segment);
}

static int createStagingFile(const std::string &stagingName, const std::string &fileName) {
    std::string stagingFile = stagingName + ".XXXXXX";
    int fd = mkstemp(&stagingFile[0]);
    if (fd < 0 || unlink(stagingFile.c_str()) != 0) {
        int error = errno;
        Debug(Debug::ERROR) << "Cannot create " << stagingFile << " to upload " << fileName << ": " << strerror(error) << "\n";
        EXIT(EXIT_FAILURE);
    }
    return fd;
}

static void resizeSegments(S3Upload &upload, size_t segmentCount) {
    if (upload.coveredBytes.size() < segmentCount) {
        upload.coveredBytes.resize(segmentCount, 0);
        upload.holeBytes.resize(segmentCount, 0);
        upload.isUploaded.resize(segmentCount, 0);
        upload.segmentFds.resize(segmentCount, -1);
        upload.writtenEnds.resize(segmentCount, 0);
    }
}

FILE *S3Client::createUpload(const std::string &fileName) {
    std::string stagingName = stagingDirectory + "/" + FileUtil::baseName(fileName) + ".upload";
    int fd = createStagingFile(stagingName, fileName);
    FILE *file = fdopen(fd, "w+");
    if (file == NULL) {
        Debug(Debug::ERROR) << "Cannot open " << stagingName << "\n";
        EXIT(EXIT_FAILURE);
    }
    std::lock_guard<std::mutex> lock(uploadMutex);
    S3Upload &upload = uploads[fd];
    upload.objectPath = getObjectPath(fileName);
    upload.stagingName = stagingName;
    resizeSegments(upload, 1);
    upload.segmentFds[0] = fd;
    return file;
}

bool S3Client::isUpload(int fd) {
    if (enabled == false) {
        return false;
    }
    std::lock_guard<std::mutex> lock(uploadMutex);
    return uploads.find(fd) != uploads.end();
}

size_t S3Client::getMaxStagingSize() {
    if (enabled == false) {
        return 0;
    }
    std::lock_guard<std::mutex> lock(uploadMutex);
    return (2 * uploads.size() + 3 * maxHandles) * SEGMENT_SIZE;
}

static void addWrittenRange(int fd, size_t offset, size_t size, bool isHole) {
    if (S3Client::isEnabled() == false || size == 0) {
        return;
    }
    const size_t segmentSize = S3Client::SEGMENT_SIZE;
    std::vector<S3StagedSegment> fullSegments;
    std::string objectPath;
    std::string stagingName;
    {
        std::lock_guard<std::mutex> lock(uploadMutex);
        std::map<int, S3Upload>::iterator it = uploads.find(fd);
        if (it == uploads.end()) {
            return;
        }
        S3Upload &upload = it->second;
        size_t lastSegment = (offset + size - 1) / segmentSize;
        resizeSegments(upload, lastSegment + 1);
        for (size_t segment = offset / segmentSize; segment <= lastSegment; segment++) {
            size_t segmentStart = segment * segmentSize;
            size_t end = std::min(offset + size, segmentStart + segmentSize) - segmentStart;
            size_t bytes = end - (std::max(offset, segmentStart) - segmentStart);
            upload.coveredBytes[segment] += bytes;
            upload.holeBytes[segment] += isHole ? bytes : 0;
            upload.writtenEnds[segment] = isHole ? upload.writtenEnds[segment] : std::max(upload.writtenEnds[segment], end);
            // keep the header segment writable
            if (segment > 0 && upload.coveredBytes[segment] == segmentSize && upload.holeBytes[segment] < segmentSize && upload.isUploaded[segment] == 0) {
                upload.isUploaded[segment] = 1;
                S3StagedSegment full = { segment, upload.segmentFds[segment], upload.writtenEnds[segment] };
                fullSegments.push_back(full);
                upload.segmentFds[segment] = -1;
            }
        }
        if (fullSegments.empty()) {
            return;
        }
        objectPath = upload.objectPath;
        stagingName = upload.stagingName;
    }
    for (size_t i = 0; i < fullSegments.size(); i++) {
        std::string segmentStagingName = getSegmentStagingName(stagingName, fullSegments[i].segment);
        putSegment(fullSegments[i].fd, segmentStagingName, objectPath, fullSegments[i].segment, segmentSize, fullSegments[i].dataSize);
        close(fullSegments[i].fd);
    }
}

void S3Client::write(int fd, const char *fileName, const char *data, size_t size, size_t offset) {
    std::vector<int> segmentFds;
    std::string stagingName;
    if (enabled && size > 0) {
        std::lock_guard<std::mutex> lock(uploadMutex);
        std::map<int, S3Upload>::iterator it = uploads.find(fd);
        if (it != uploads.end()) {
            S3Upload &upload = it->second;
            size_t lastSegment = (offset + size - 1) / SEGMENT_SIZE;
            resizeSegments(upload, lastSegment + 1);
            for (size_t segment = offset / SEGMENT_SIZE; segment <= lastSegment; segment++) {
                if (upload.segmentFds[segment] < 0) {
                    upload.segmentFds[segment] = createStagingFile(getSegmentStagingName(upload.stagingName, segment), fileName);
                }
                segmentFds.push_back(upload.segmentFds[segment]);
            }
            stagingName = upload.stagingName;
        }
    }
    if (segmentFds.empty()) {
        FileUtil::pwriteAll(fd, fileName, data, size, offset);
        return;
    }
    for (size_t done = 0, i = 0; done < size; i++) {
        size_t segment = (offset + done) / SEGMENT_SIZE;
        size_t segmentOffset = offset + done - segment * SEGMENT_SIZE;
        size_t bytes = std::min(size - done, SEGMENT_SIZE - segmentOffset);
        FileUtil::pwriteAll(segmentFds[i], getSegmentStagingName(stagingName, segment).c_str(), data + done, bytes, segmentOffset);
        done += bytes;
    }
    addWrittenRange(fd, offset, size, false);
}

void S3Client::addHole(int fd, size_t offset, size_t size) {
    addWrittenRange(fd, offset, size, true);
}

void S3Client::finishUpload(FILE *file) {
    int fd = fileno(file);
    S3Upload upload;
    {
        std::lock_guard<std::mutex> lock(uploadMutex);
        std::map<int, S3Upload>::iterator it = uploads.find(fd);
        std::swap(upload, it->second);
        uploads.erase(it);
    }
    struct stat st;
    if (fflush(file) != 0 || fstat(fd, &st) != 0) {
        int error = errno;
        Debug(Debug::ERROR) << "Cannot write " << upload.stagingName << ": " << strerror(error) << "\n";
        EXIT(EXIT_FAILURE);
    }
    size_t fileSize = st.st_size;
    for (size_t segment = 1; segment < upload.writtenEnds.size(); segment++) {
        if (upload.writtenEnds[segment] > 0) {
            fileSize = std::max(fileSize, segment * SEGMENT_SIZE + upload.writtenEnds[segment]);
        }
    }
    size_t segmentCount = (fileSize + SEGMENT_SIZE - 1) / SEGMENT_SIZE;
    resizeSegments(upload, segmentCount);
    // use fstat for the first segment
    upload.writtenEnds[0] = st.st_size;
    std::vector<size_t> segments;
    for (size_t segment = 0; segment < segmentCount; segment++) {
        if (upload.isUploaded[segment] == 0 && upload.holeBytes[segment] < std::min(SEGMENT_SIZE, fileSize - segment * SEGMENT_SIZE)) {
            segments.push_back(segment);
        }
    }
    int threads = static_cast<int>(std::max((size_t) 1, std::min(segments.size(), maxHandles)));
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
    for (size_t i = 0; i < segments.size(); i++) {
        size_t size = std::min(SEGMENT_SIZE, fileSize - segments[i] * SEGMENT_SIZE);
        putSegment(upload.segmentFds[segments[i]], getSegmentStagingName(upload.stagingName, segments[i]), upload.objectPath, segments[i], size, upload.writtenEnds[segments[i]]);
    }
    for (size_t segment = 1; segment < upload.segmentFds.size(); segment++) {
        if (upload.segmentFds[segment] >= 0) {
            close(upload.segmentFds[segment]);
        }
    }
    if (fclose(file) != 0) {
        int error = errno;
        Debug(Debug::ERROR) << "Cannot close " << upload.stagingName << ": " << strerror(error) << "\n";
        EXIT(EXIT_FAILURE);
    }
}

void S3Client::read(const std::string &fileName, char *destination, size_t offset, size_t size) {
    std::string objectPath = getObjectPath(fileName);
    for (size_t done = 0; done < size;) {
        size_t segment = (offset + done) / SEGMENT_SIZE;
        size_t begin = offset + done - segment * SEGMENT_SIZE;
        size_t bytes = std::min(size - done, SEGMENT_SIZE - begin);
        S3Request request("GET", getSegmentObjectKey(objectPath, segment));
        request.headers.push_back(std::make_pair("range", "bytes=" + SSTR(begin) + "-" + SSTR(begin + bytes - 1)));
        request.download = destination + done;
        request.downloadSize = bytes;
        std::string body;
        perform(request, body, false);
        done += bytes;
    }
}

void S3Client::addSegmentObjectKeys(std::vector<std::string> &objectKeys, const std::string &fileName, size_t offset, size_t size, size_t fileSize) {
    std::string objectPath = getObjectPath(fileName);
    for (size_t segment = (offset + SEGMENT_SIZE - 1) / SEGMENT_SIZE; segment * SEGMENT_SIZE < std::min(offset + size, fileSize); segment++) {
        if (std::min((segment + 1) * SEGMENT_SIZE, fileSize) <= offset + size) {
            objectKeys.push_back(getSegmentObjectKey(objectPath, segment));
        }
    }
}

static void warnRemoveFailure(long status, const std::string &body) {
    static int warned = 0;
    if (__sync_bool_compare_and_swap(&warned, 0, 1)) {
        std::string code = getXmlValue(body, "Code");
        Debug(Debug::WARNING) << "Cannot delete temporary objects in s3://" << bucket << "/" << keyPrefix << " ("
                              << ((status == 0) ? body : "HTTP " + SSTR(status) + (code.empty() ? "" : " " + code)) << "). Please delete them after the run\n";
    }
}

// DeleteObjects takes up to 1,000 keys
void S3Client::removeObjects(const std::vector<std::string> &objectKeys) {
    size_t requests = (objectKeys.size() + 999) / 1000;
    int threads = static_cast<int>(std::max((size_t) 1, std::min(requests, std::max(maxHandles, CLEANUP_CONNECTIONS))));
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
    for (size_t requestIdx = 0; requestIdx < requests; requestIdx++) {
        size_t first = requestIdx * 1000;
        size_t end = std::min(first + 1000, objectKeys.size());
        std::string xml = "<?xml version=\"1.0\" encoding=\"UTF-8\"?><Delete xmlns=\"http://s3.amazonaws.com/doc/2006-03-01/\"><Quiet>true</Quiet>";
        for (size_t i = first; i < end; i++) {
            xml += "<Object><Key>";
            for (size_t c = 0; c < objectKeys[i].size(); c++) {
                xml += (objectKeys[i][c] == '&') ? "&amp;" : (objectKeys[i][c] == '<') ? "&lt;" : (objectKeys[i][c] == '>') ? "&gt;" : std::string(1, objectKeys[i][c]);
            }
            xml += "</Key></Object>";
        }
        xml += "</Delete>";
        S3Request request("POST", "");
        request.query = "delete";
        request.headers.push_back(std::make_pair("content-md5", md5Base64(xml)));
        request.headers.push_back(std::make_pair("content-type", "application/xml"));
        request.upload = xml.data();
        request.uploadSize = xml.size();
        std::string body;
        long status = perform(request, body, true);
        if (status != 200 || body.find("<Error>") != std::string::npos) {
            warnRemoveFailure(status, body);
        }
    }
}

// list each of the 256 hash partitions
void S3Client::removeFiles(const std::string &fileNamePrefix) {
    const std::string objectPathPrefix = getObjectPath(fileNamePrefix);
    std::vector<std::vector<std::string> > objectKeys(256);
    int threads = static_cast<int>(std::min(objectKeys.size(), std::max(maxHandles, CLEANUP_CONNECTIONS)));
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
    for (size_t hash = 0; hash < objectKeys.size(); hash++) {
        char hashName[3];
        snprintf(hashName, sizeof(hashName), "%02x", static_cast<unsigned int>(hash));
        const std::string prefix = keyPrefix + hashName + "/" + objectPathPrefix;
        std::string token;
        do {
            S3Request request("GET", "");
            request.query = (token.empty() ? "" : "continuation-token=" + uriEncode(token, true) + "&") + "list-type=2&prefix=" + uriEncode(prefix, true);
            std::string body;
            long status = perform(request, body, true);
            if (status != 200) {
                warnRemoveFailure(status, body);
                break;
            }
            for (size_t begin = body.find("<Key>"); begin != std::string::npos; begin = body.find("<Key>", begin)) {
                begin += strlen("<Key>");
                objectKeys[hash].push_back(unescapeXml(body.substr(begin, body.find("</Key>", begin) - begin)));
            }
            token = (getXmlValue(body, "IsTruncated") == "true") ? getXmlValue(body, "NextContinuationToken") : "";
        } while (token.empty() == false);
    }
    for (size_t hash = 1; hash < objectKeys.size(); hash++) {
        objectKeys[0].insert(objectKeys[0].end(), objectKeys[hash].begin(), objectKeys[hash].end());
    }
    removeObjects(objectKeys[0]);
}

#else
void S3Client::init(const std::string &, const std::string &, int) {
    Debug(Debug::ERROR) << "MMseqs2 was not compiled with S3 support. Cannot use --s3-tmp\n";
    EXIT(EXIT_FAILURE);
}

FILE *S3Client::createUpload(const std::string &) {
    return NULL;
}

bool S3Client::isUpload(int) {
    return false;
}

void S3Client::write(int fd, const char *fileName, const char *data, size_t size, size_t offset) {
    FileUtil::pwriteAll(fd, fileName, data, size, offset);
}

void S3Client::addHole(int, size_t, size_t) {}

void S3Client::finishUpload(FILE *) {}

void S3Client::read(const std::string &, char *, size_t, size_t) {}

void S3Client::addSegmentObjectKeys(std::vector<std::string> &, const std::string &, size_t, size_t, size_t) {}

void S3Client::removeObjects(const std::vector<std::string> &) {}

void S3Client::removeFiles(const std::string &) {}

size_t S3Client::getMaxStagingSize() {
    return 0;
}
#endif
